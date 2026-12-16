# mkfn-divsum2 — Divisor Sum Sprint: Fastest Python

[![bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/aditisstillalive/mkfn-divsum2/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/aditisstillalive/mkfn-divsum2/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

`main.py` reads up to 128 integers `2 <= X <= 2^62 - 1` and prints sigma(X), the sum of all
positive divisors of each one. It uses Python 3.13 and the standard library only.

## How it works

1. **Small primes**: one `gcd(X, product of primes < 1000)` call shows which small primes
   divide X. Only those primes are divided out.
2. **Primality**: deterministic Miller-Rabin. Bases {2, 7, 61} cover n < 4,759,123,141, and
   the 7-base set {2, 325, 9375, 28178, 450775, 9780504, 1795265022} covers every n < 2^64.
   A leftover below 1000² is prime without a test.
3. **Prime powers**: exact integer square, cube and fifth roots catch p², p³, p⁵ and (pq)² before any
   rho run. No floating-point square-root test is used.
4. **CRT rho cohorts**: up to 6 hard composites run Pollard–Brent in one shared sequence
   modulo their product N. The constant is chosen by CRT, so each member's residue is its own
   rho walk. One Python step serves the whole cohort, and the shared Brent schedule skips
   products in its advance half. The gcd runs every 64 steps, with a per-member replay when a
   chunk catches both factors. A walk that closes without a factor is requeued with the next
   constant.
5. **Sum**: the product of (p^(e+1) − 1)/(p − 1). Python integers are exact, so sums past
   2^64 are fine.

Output is one line per number, LF-terminated.
