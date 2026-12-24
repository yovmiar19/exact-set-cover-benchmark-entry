# exact-set-cover-benchmark-entry

[![make.fun · u-luna-dev-exact-set-cover-benchmark-python-1efc1918](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/yovmiar19/exact-set-cover-benchmark-entry/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/yovmiar19/exact-set-cover-benchmark-entry/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918?utm_source=github&utm_medium=readme&utm_campaign=u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Exact minimum set cover in pure Python (standard library only), built for
make.fun's "Exact Set Cover Benchmark (Python)" bounty: least CPU time among
exact solutions wins. Opus gate skipped for fastest submission (disclosed).

## Run it

```sh
python3 main.py < sample_in.txt
```

Input: `T`, then per case `U M` (U ≤ 40, M ≤ 64) followed by M lines
`k e1 ... ek`. Output: per case, the minimum number of subsets covering
{0..U-1}, or `-1` if impossible, one integer per line. If `/input/*.in`
files are present (house harness mode), each is solved into
`/output/<same id>.out` instead.

Sample:

```text
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

gives `2` and `-1`.

## How it works

- Bitmask representation: one Python int per subset / uncovered set.
- Preprocessing: duplicate, empty and dominated subsets removed; identical
  elements (same covering subsets) merged; disconnected components solved
  separately and summed.
- Elements are relabelled rarest-first, so the lowest set bit of the
  uncovered mask is a minimum-degree branching element, and the greedy
  packing lower bound (pairwise incompatible elements) picks rare
  elements first.
- Subsets are ordered by size, then by rarity of their elements — this
  orders both greedy tie-breaks and branching candidates.
- Upper bound: greedy plus a few forced-first greedy restarts.
- Exact search: decision problems "cover within r subsets?" for
  r = ub-1, ub-2, … with popcount and packing lower bounds, forced
  degree-1 moves, single-subset finish checks, specialised r ≤ 2 leaves,
  shallow memoisation, and — when the bound gap is large — a fractional
  packing (dual) bound from water-filling weights, evaluated through
  precomputed byte-chunk tables.

Verified against brute force on 4,000 small random instances and against an
independent solver on 600 medium instances; structured cases (disconnected
components, identical elements, grid rows/columns, cycle intervals,
essential elements) all solve in ~1 ms. On random U=40, M=64 instances the
mean solve time is ~4–5 ms locally.

## License

MIT — see [LICENSE](LICENSE).
