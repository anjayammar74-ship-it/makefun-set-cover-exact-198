# makefun-set-cover-exact-198

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/anjayammar74-ship-it/makefun-set-cover-exact-198/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/anjayammar74-ship-it/makefun-set-cover-exact-198/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set-cover solver in pure Python (standard library only)
for the [make.fun](https://make.fun) bounty "Exact Set Cover Benchmark (Python)": batches of
instances (U<=40 elements, M<=64 subsets), one exact minimum (or -1)
per line, least CPU wins.

## Method

- Bitmask integers; essential-set, dominated-set and dominated-element
  reductions; connected-component split.
- Upper bound: greedy variants plus large-neighborhood repair.
- Lower bounds: fractional-packing (dual LP) weights from penalized
  coordinate ascent, maximal packing, and top-k subset-size prefix.
- Branch-and-bound on the minimum-degree element, candidates ordered
  by weighted gain, with memoization.

## Run

```sh
python3 main.py < sample.txt
```

Input: `T`, then per case `U M` followed by M lines `k i1 ... ik`.
Output: T lines, the exact minimum number of subsets covering
{0..U-1}, or -1 if impossible.
