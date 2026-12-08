# 0/1 Knapsack Blitz — Fastest Exact Solver

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![make.fun rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/sw897636-web/knapsack-blitz-20261208/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![make.fun reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/sw897636-web/knapsack-blitz-20261208/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the [0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313) bounty on [make.fun](https://make.fun). One Python 3.13 program, standard library only, that solves a batch of exact 0/1 knapsack cases as fast as possible.

## How it works

Each case is dispatched, on its own numbers, to the cheapest exact method for a bound the case meets:

| Check (in order) | Method | When it wins |
| --- | --- | --- |
| Usable items' total weight <= W | Answer is the total value | All-fit cases, nearly free |
| n <= 30 and meet-in-the-middle is cheapest | Meet in the middle | Huge weights/values, small n |
| n x Weff <= n x total value | Capacity DP | Small effective capacity |
| Otherwise | Value DP (min weight per value) | Small total value |

Details that make it fast rather than merely correct:

- **Filter first, one pass:** items heavier than W and value-0 items are dropped while summing weights and values; the all-fit check then fires before any DP.
- **Clamped capacity:** `Weff = min(W, sum of usable weights)` — slack above the total weight is meaningless, so the capacity bound applies far more often than raw `n x W` suggests.
- **Meet in the middle:** halves split by balanced weight sums (not counts); the second half is Pareto-pruned to strictly increasing best values and matched with `bisect` (exact fits included, `<=`).
- **DP inner loops are list comprehensions** over snapshots of the pre-item state (slice copies), so each item is used at most once and the loop runs at comprehension speed, not textbook-loop speed. Measured locally: ~125 ns per DP cell vs ~160 ns for an explicit loop on the same machine.
- **Buffers are allocated once and reused** across cases, reset by C-speed slice assignment of the touched prefix only; with T up to 2000, per-case allocation would otherwise dominate.
- **Bulk parse:** the whole input file is read once and converted with a single `map(int, ...)` over the flattened token stream — no per-line splitting.
- **No naive dominance pruning:** dropping a "worse" item breaks 0/1 semantics when the dominator is already in the solution, so it is never done.

## I/O contract

- Reads the single file in the input directory (`$MAKEFUN_INPUT_DIR`, falling back to `/input`) and writes answers to the output directory (`$MAKEFUN_OUTPUT_DIR`, falling back to `/output`) under the same case id (`<id>.out`). Standard input is closed and standard output is not read. The output directory is created if it does not exist.
- Input: `T`, then per case `N W` followed by `N` lines of `weight value`.
- Output: `T` lines, one maximum total value per case, in input order.
- Deterministic: no randomness, no dict-order dependence, no time dependence — two runs write byte-identical outputs (verified).

## Local validation

- `grade-local` (kit, `--driver process`, Python 3.13.9): **100/100, 4/4 public examples passed** (ex1-brief, ex2-brief, ex3-edges, p1-practice), L1 regrade reproduced byte for byte.
- End-to-end runs (Python 3.13 startup + parse + solve + write, local shared VM): ex1-brief 37–66 ms (cap 1000 ms), ex2-brief 35 ms (cap 1000 ms), ex3-edges 37–46 ms (cap 1000 ms), p1-practice 202–228 ms (cap 1600 ms).
- Differential tests vs brute-force enumeration (n <= 20, 600 random trials across all four bound kinds) plus 10 hand-made edge cases (N = 0, W = 0, exact fits, value-0 items, the ex2 trap where the answer is 11 not 6, taking an item twice would win, W = 1e18 all-fit): all match exactly.
- Synthetic worst cases (solve only, same VM): N = 150, W = 8000 ~153 ms; N = 20000, W = 60 ~148 ms; N = 20000, W = 4000 with 250 usable ~99 ms; N = 30 meet-in-the-middle ~89 ms; N = 500, values 1–4 ~68–98 ms; 15000 items all-fit with W = 1e18 ~0 ms (early exit); T = 2000 small cases ~100–138 ms. The graders run Python about 4–5x slower than a fast laptop, so the largest DP cases (~1.2M cells) sit at roughly half their 1.5–1.6 s caps on grader hardware.

## Files

- `main.py` — the solver (Python 3.13, standard library only).
- `README.md` — this file.
- `LICENSE` — MIT.
