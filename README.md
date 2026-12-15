# Crack 128 Big Numbers — Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/febry10/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/febry10/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty "Crack 128 Big Numbers: Fastest Python
Factorer": factor up to 128 integers (2 <= X <= 2^62 - 1) as fast as
possible, well inside the 0.75 s per-case cap.

Approach (`main.py`, standard library only):

1. Strip factors of 2, trial-divide by the primes below 1000.
2. Deterministic Miller-Rabin (bases 2, 325, 9375, 28178, 450775,
   9780504, 1795265022 — exact below 2^64).
3. Perfect-square / perfect-cube shortcut (Pollard rho is slow on prime
   powers).
4. Batch GCD across the remaining composites — if the generator reused a
   prime across numbers, those crack for free.
5. Pollard's rho with Brent's cycle search, gcd batched every 128 steps,
   driven by a deterministic splitmix64 stream seeded from n, so repeated
   runs write identical bytes.

Local timings (CPython 3.12, this VM): public examples 37–115 ms;
synthetic worst-case test (5 semiprimes with both factors near 2^31,
11 with factors above 2^24, 112 mixed numbers) ~215 ms.
