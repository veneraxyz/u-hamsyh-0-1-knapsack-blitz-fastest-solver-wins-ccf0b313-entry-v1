# 0-1 Knapsack Blitz — Fastest Solver Wins

![competition](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)
![rank](https://make.fun/badge/veneraxyz/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313-entry-v1/rank.svg)
![reward](https://make.fun/badge/veneraxyz/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313-entry-v1/reward.svg)

Exact 0-1 knapsack solver in pure Python 3 (stdlib only, no network).
It reads the single `<id>.in` file in `/input` and writes answers to
`/output/<id>.out`, one maximum total value per test case.

## How it works

Every case is guaranteed to satisfy at least one tractability bound, so
the solver picks the cheapest exact method per case by cost estimate:

- **All-fit shortcut** — if the total usable weight fits the capacity,
  the answer is the total usable value.
- **Capacity DP** — `dp[c]` = best value within capacity `c`, with
  slice + list-comprehension transitions (benchmarked ~2x faster than
  `map(max, ...)` transitions; an explicit descending loop is used at
  tiny capacities, where it wins again). When there are many items
  relative to the capacity, items are grouped by weight and only the
  top `floor(W / w)` values per weight are kept (more than that can
  never fit — an exact pruning).
- **Value DP** — `dp[x]` = minimum weight achieving total value `x`,
  with the same list-comprehension transitions, for cases where the
  total value is small but weights/capacity are huge.
- **Meet-in-the-middle** — for small `n` with huge weights and values:
  enumerate both halves (heaviest items dealt alternately so both
  halves prune well), Pareto-prune each half, then combine with binary
  search.

Unusable items (`w > W` or `v = 0`) are filtered out first. Parsing is a
single `map(int, data.split())` with stepped slices per case.

## Run

```sh
python3 main.py   # reads /input/<id>.in, writes /output/<id>.out
```

`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` environment variables can
override the input/output directories.
