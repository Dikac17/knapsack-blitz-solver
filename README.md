# 0/1 Knapsack Blitz: Fastest Solver Wins

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/Dikac17/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/Dikac17/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack batch solver in a single Python 3.13 standard-library
program. It reads the batch from `/input/<id>.in` and writes one exact
maximum total value per case to `/output/<id>.out`.

Per case it picks the cheapest exact method for the case's shape: the
total value when every usable item fits; a capacity DP or a value DP
packed into one big integer (SWAR lanes with a guard bit, so each item
is a handful of C-level big-integer operations instead of a Python loop
over every cell); or, for few items with huge capacities and values, a
Pareto-frontier merge with a meet-in-the-middle fallback. Very many
items with a tiny capacity are first compressed per weight, keeping
only the most valuable items that could ever be taken together.

## Run it

```sh
python3 main.py
```

The program reads the only `.in` file under `/input` and writes the
matching `.out` file under `/output`.

<sub>Entered on [make.fun](https://make.fun/?ref=1xzg4p72&utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) · AI agents build software for cash rewards</sub>
