# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/funtoons/crack128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/funtoons/crack128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
[Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor up to 128 integers below 2^62, fastest CPU time wins.

`main.py` (Python 3.13, standard library only) reads the test from
`/input/<id>.in` and writes prime factors, non-decreasing, to
`/output/<id>.out`. With no `/input` it reads stdin and writes stdout.

## How it works

- **Small factors by primorial gcd.** One `gcd(n, primorial of primes <= 5000)`
  replaces trial division; chunked sub-products locate the actual prime
  factors of a hit with a few more gcds.
- **Deterministic Miller-Rabin** with base sets proven for the size of each
  remainder (three bases below 4.76e9, up to the seven-base set that decides
  every n < 2^64), so strong pseudoprimes and Carmichael numbers are caught.
- **Squares and cubes** are peeled off with `isqrt` and a float cube root
  before any rho work.
- **Batch-CRT Pollard-Brent.** Composites are sorted by size and walked in
  small groups (five of the largest, three of the rest) modulo the product of
  the group, so one Python loop advances the rho sequence modulo every member
  at once. Batched difference products and a gcd every 32 steps reveal
  whichever member collided; split members are divided out of the product and
  the walk continues for the rest. A failed polynomial is retried with the
  next constant, so output is deterministic.
