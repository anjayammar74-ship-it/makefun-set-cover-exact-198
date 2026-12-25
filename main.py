"""Exact minimum set cover (U<=40, M<=64), least CPU.

Bitmask branch-and-bound: essential/dominated reductions, component
split, greedy+LNS upper bound, fractional-packing (dual LP) weights via
penalized coordinate ascent as a node lower bound, packing bound,
minimum-degree branching ordered by weighted gain, memoization.
"""
import math
import sys
sys.setrecursionlimit(10000)

def solve_one(U, masks):
    full = (1 << U) - 1
    # dedup, drop empty
    masks = list({m for m in masks if m})
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if full == 0:
        return 0

    forced = 0
    uncovered = full

    # --- reductions loop: essential sets, dominated sets, dominated elements
    while True:
        # restrict masks to uncovered, dedup
        masks = list({m & uncovered for m in masks if m & uncovered})
        if not uncovered:
            return forced
        # coverage count / owner per element
        cov = [0] * U          # bitmask over set indices (<=64 after dedup? may exceed if many dup removed; M<=64 ok)
        cnt = [0] * U
        u = uncovered
        # build cov
        for i, m in enumerate(masks):
            mm = m
            bit = 1 << i
            while mm:
                lsb = mm & -mm
                e = lsb.bit_length() - 1
                cov[e] |= bit
                cnt[e] += 1
                mm ^= lsb
        # essential: element with cnt==1
        essential = 0
        u = uncovered
        while u:
            lsb = u & -u
            e = lsb.bit_length() - 1
            u ^= lsb
            if cnt[e] == 0:
                return -1
            if cnt[e] == 1:
                essential |= masks[cov[e].bit_length() - 1]
        if essential:
            # count distinct essential sets
            taken = set()
            u = uncovered
            while u:
                lsb = u & -u
                e = lsb.bit_length() - 1
                u ^= lsb
                if cnt[e] == 1:
                    taken.add(cov[e].bit_length() - 1)
            forced += len(taken)
            uncovered &= ~essential
            if not uncovered:
                return forced
            continue
        # dominated elements: a redundant if exists b!=a with cov[b] subset cov[a]
        # (covering b then automatically covers a). Keep one of equals.
        elems = []
        u = uncovered
        while u:
            lsb = u & -u
            elems.append(lsb.bit_length() - 1)
            u ^= lsb
        elems.sort(key=lambda e: cnt[e])
        redundant = 0
        kept = []
        for a in elems:
            ca = cov[a]
            dom = False
            for b in kept:
                if cov[b] & ~ca == 0:   # cov[b] <= cov[a]
                    dom = True
                    break
            if dom:
                redundant |= 1 << a
            else:
                kept.append(a)
        if redundant:
            uncovered &= ~redundant
            if not uncovered:
                return forced
            continue
        # dominated sets: drop m if another mask is a superset
        masks.sort(key=lambda m: -m.bit_count())
        kept_masks = []
        dropped = False
        for m in masks:
            if any(m & ~k == 0 for k in kept_masks):
                dropped = True
            else:
                kept_masks.append(m)
        masks = kept_masks
        if dropped:
            continue
        break

    # --- split into connected components (elements linked by a set)
    comps = []
    remaining = uncovered
    while remaining:
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            for m in masks:
                if m & frontier:
                    nxt |= m
            nxt &= remaining & ~comp
            comp |= nxt
            frontier = nxt
        comps.append(comp)
        remaining &= ~comp

    total = forced
    for comp in comps:
        cmasks = [m & comp for m in masks if m & comp]
        total += solve_component(comp, cmasks, U)
    return total


def solve_component(comp, masks, U):
    masks = list({m for m in masks if m})
    M = len(masks)
    elems = []
    u = comp
    while u:
        lsb = u & -u
        elems.append(lsb.bit_length() - 1)
        u ^= lsb
    by_elem = [[] for _ in range(U)]      # masks covering e
    by_idx = [[] for _ in range(U)]       # set indices covering e
    conflict = [0] * U
    for i, m in enumerate(masks):
        mm = m
        while mm:
            lsb = mm & -mm
            e = lsb.bit_length() - 1
            by_elem[e].append(m)
            by_idx[e].append(i)
            conflict[e] |= m
            mm ^= lsb
    by_idx = [tuple(x) for x in by_idx]
    maxk = max(m.bit_count() for m in masks)
    pack_order = sorted(elems, key=lambda e: (conflict[e] & comp).bit_count())
    deg_order = sorted(elems, key=lambda e: len(by_elem[e]))

    def packing_lb(unc, need):
        # return pack size, early-stop at >= need
        rest = unc
        pack = 0
        for e in pack_order:
            if rest >> e & 1:
                pack += 1
                if pack >= need:
                    return pack
                rest &= ~conflict[e]
                if not rest:
                    break
        return pack

    def root_lb():
        pop = comp.bit_count()
        lb = (pop + maxk - 1) // maxk
        p = packing_lb(comp, 10 ** 9)
        return p if p > lb else lb

    # ---- upper bound
    def greedy(noise=None):
        unc = comp
        chosen = []
        while unc:
            bi = -1
            bs = -1.0
            if noise is None:
                for i, m in enumerate(masks):
                    g = (m & unc).bit_count()
                    if g > bs:
                        bs = g
                        bi = i
            else:
                for i, m in enumerate(masks):
                    g = (m & unc).bit_count()
                    if g:
                        s = g + noise[i]
                        if s > bs:
                            bs = s
                            bi = i
            chosen.append(bi)
            unc &= ~masks[bi]
        # prune redundant
        i = len(chosen) - 1
        while i >= 0:
            cov = 0
            for j, ci in enumerate(chosen):
                if j != i:
                    cov |= masks[ci]
            if cov & comp == comp:
                chosen.pop(i)
            i -= 1
        return chosen

    lb = root_lb()
    best_sol = greedy()
    best = len(best_sol)
    if lb >= best:
        return best
    # ---- fractional packing weights w (dual LP approx via penalized
    # coordinate ascent): sum_{e in S} w_e <= 1 for every set S, so
    # sum_{e in unc} w_e lower-bounds sets still needed.
    w = [0.0] * U
    t = [0.0] * M
    rho = 2.0
    for sweep in range(16):
        if sweep == 5:
            rho = 6.0
        elif sweep == 10:
            rho = 18.0
        inv = 1.0 / rho
        for e in elems:
            idx = by_idx[e]
            if not idx:
                continue
            ts = [t[s] for s in idx]
            delta = 0.0
            for _ in range(4):
                act_n = 0
                act_sum = 0.0
                min_slack = 9e9
                thr = 1.0 - delta
                for tv in ts:
                    if tv > thr - 1e-12:
                        act_n += 1
                        act_sum += tv - 1.0
                    elif 1.0 - tv < min_slack:
                        min_slack = 1.0 - tv
                nd = min_slack if act_n == 0 else (inv - act_sum) / act_n
                if -1e-10 < nd - delta < 1e-10:
                    delta = nd
                    break
                delta = nd
            if delta < -w[e]:
                delta = -w[e]
            if delta > 1e-12 or delta < -1e-12:
                w[e] += delta
                for s in idx:
                    t[s] += delta
    mx = max(t) if t else 1.0
    if mx > 1.0:
        scale = (1.0 - 1e-7) / mx
        w = [v * scale for v in w]
    wsum0 = sum(w[e] for e in elems)
    lb = max(lb, math.ceil(wsum0 - 1e-7))
    if lb >= best:
        return best
    # byte tables for fast weighted gain of a mask
    wtabs = []
    for pos in range(5):
        tab = [0.0]
        for wi in w[pos * 8:(pos + 1) * 8]:
            tab += [v + wi for v in tab]
        wtabs.append(tab)
    T0, T1, T2, T3, T4 = wtabs
    x = 987654321
    for trial in range(4):
        noise = []
        for _ in range(M):
            x = (x * 1664525 + 1013904223) & 0xFFFFFFFF
            noise.append(((x >> 8) & 0xFFFF) / 65536.0 * 0.95)
        sol = greedy(noise)
        if len(sol) < best:
            best = len(sol)
            best_sol = sol
            if lb >= best:
                return best
    # LNS: remove 3 random chosen, greedy-repair randomized
    for trial in range(10):
        if len(best_sol) <= 3:
            break
        rest = list(best_sol)
        for _ in range(3):
            x = (x * 1664525 + 1013904223) & 0xFFFFFFFF
            rest.pop(x % len(rest))
        cov = 0
        for ci in rest:
            cov |= masks[ci]
        unc = comp & ~cov
        noise = []
        for _ in range(M):
            x = (x * 1664525 + 1013904223) & 0xFFFFFFFF
            noise.append(((x >> 8) & 0xFFFF) / 65536.0 * 0.95)
        add = []
        while unc:
            bi = -1
            bs = -1.0
            for i, m in enumerate(masks):
                g = (m & unc).bit_count()
                if g:
                    s = g + noise[i]
                    if s > bs:
                        bs = s
                        bi = i
            add.append(bi)
            unc &= ~masks[bi]
        if len(rest) + len(add) < best:
            sol = rest + add
            # prune
            i = len(sol) - 1
            while i >= 0:
                cov = 0
                for j, ci in enumerate(sol):
                    if j != i:
                        cov |= masks[ci]
                if cov & comp == comp:
                    sol.pop(i)
                i -= 1
            if len(sol) < best:
                best = len(sol)
                best_sol = sol
                if lb >= best:
                    return best

    # ---- lean branch and bound
    memo = {}
    bc = int.bit_count
    sizes = sorted((m.bit_count() for m in masks), reverse=True)
    prefix = [0]
    for sz in sizes:
        prefix.append(prefix[-1] + sz)

    def dfs(unc, depth, wsum):
        nonlocal best
        if not unc:
            if depth < best:
                best = depth
            return
        need = best - depth          # prune if LB >= need
        if need <= 0:
            return
        if wsum > need - 1 + 1e-7:   # ceil(wsum) >= need
            return
        prev = memo.get(unc)
        if prev is not None and prev <= depth:
            return
        pop = bc(unc)
        if need - 1 < len(prefix) and prefix[need - 1] < pop:
            memo[unc] = depth
            return
        if packing_lb(unc, need) >= need:
            memo[unc] = depth
            return
        memo[unc] = depth
        # branch element: first uncovered in static degree order
        be = -1
        for e in deg_order:
            if unc >> e & 1:
                be = e
                break
        scored = [(T0[m & 255] + T1[m >> 8 & 255] + T2[m >> 16 & 255] +
                   T3[m >> 24 & 255] + T4[m >> 32], m)
                  for m in {m & unc for m in by_elem[be]}]
        scored.sort(reverse=True)
        kept = []
        for wg, m in scored:
            for k, _ in kept:
                if m & ~k == 0:
                    break
            else:
                kept.append((m, wg))
        nd = depth + 1
        for m, wg in kept:
            dfs(unc & ~m, nd, wsum - wg)
            if nd >= best:
                return

    dfs(comp, 0, wsum0)
    return best


def main():
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    T = data[0]
    idx = 1
    n = len(data)
    out = []
    for _ in range(T):
        if idx >= n:
            break
        U = data[idx]; M = data[idx + 1]; idx += 2
        masks = []
        for _ in range(M):
            k = data[idx]; idx += 1
            m = 0
            for j in range(idx, idx + k):
                m |= 1 << data[j]
            idx += k
            masks.append(m)
        out.append(str(solve_one(U, masks)))
    sys.stdout.write("\n".join(out) + ("\n" if out else ""))


if __name__ == "__main__":
    main()
