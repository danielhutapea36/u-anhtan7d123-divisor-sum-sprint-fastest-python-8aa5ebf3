[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/danielhutapea36/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/danielhutapea36/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python

Entry for the make.fun bounty
**"Divisor Sum Sprint: Fastest Python"**
(`u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3`),
free entry, prize $2.01, entries close 2026-12-20T00:00Z.

## The task

`main.py` reads one test's numbers from the single file in `/input`
(first line N, then N lines each holding one integer X,
2 <= X <= 2^62 - 1) and writes one line per X to the matching file in
`/output`: sigma(X), the sum of all positive divisors of X (1 and X
included), as an exact integer. Time limit 1.4 s wall per test,
Python 3.13, standard library only, no network.

## How it works

Exact integer arithmetic throughout (no floats, no 64-bit overflow:
sigma(X) can pass 2^64).

1. **Trial division** by the primes below 1000 (sieve at import).
2. **Deterministic Miller-Rabin** valid below 2^64, bases
   2, 325, 9375, 28178, 450775, 9780504, 1795265022. This matters:
   the hidden tests deliberately include strong pseudoprimes to small
   bases and Carmichael numbers (561, 341550071728321, ...), so a
   few-base test would fail.
3. **Pollard's rho, Brent's cycle search**, gcd every 128 steps via
   C `math.gcd`, trying constants 1, 2, 3, 5, 7, 11, 13, 17 in order
   with a seeded RNG. The hidden tests include numbers on which
   x^2 + 1 from 2 closes its cycle without a factor, so a single
   constant is not enough.
4. sigma(X) from the factorisation:
   for X = prod p^e, sigma(X) = prod (p^(e+1) - 1) / (p - 1).
5. Repeated X values are cached; the whole input is read at once and
   the whole output written once. The RNG is seeded, so the two
   graded runs write identical bytes.

## Local checks (Python 3.12.3, this machine)

Public examples, simulated graded runs (`python3 -P -s main.py`
with /input + /output), line-by-line equality with the kit reference:

| case | result | wall time |
| --- | --- | --- |
| ex1-example | PASS | 0.073 s |
| ex2-edges | PASS | 0.136 s |
| p1-practice | PASS | 0.159 s |
| p2-full | PASS | 0.140 s |

Sanity checks, all correct: sigma(12) = 28, sigma(28) = 56,
sigma(2) = 3, sigma(6) = 12, sigma(2^62 - 1) = 6148914702689763328
(matches the kit's ex1 reference), a product of two primes near 2^31
(2147483647 x 2147483629) in 0.066 s, the rho-hard 2789 x 1277,
and pseudoprimes 341550071728321 / 2047 / 3215031751 plus Carmichael
561 (sigma = 864).

Stress test (worst case per the rules: 7 semiprimes of two primes
above 2^28 plus 10 of two primes above 2^24, plus fillers):
0.19-0.21 s wall, deterministic across two runs. All comfortably
under the 1.4 s cap.

## Decisions

- Miller-Rabin uses the full seven-base set for < 2^64 rather than
  a shorter set: the hidden tests were written to punish short sets.
- No floating point anywhere: no `isqrt`-based square test, no
  float square roots (a product of two close primes above 2^53
  would be misread as a square).
- Trial division stops at 1000: larger tables cost startup time on
  every run and rho handles the rest; the reference program used
  the same bound.
- `math.gcd` (C) replaces a Python-loop gcd; `is_prime` skips the
  redundant small-prime trial division because callers already
  trial-divided.

## Sources

- Kit: `competition.yaml` + public examples in the bounty kit
  (description, rules, hidden-test notes, reference timings).
- Miller-Rabin bases for < 2^64: Jim Sinclair's deterministic set.
- Pollard rho with Brent's cycle search: standard algorithm.
