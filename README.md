[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) [![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/syarifuddin14okt-svg/make-fun-divisor-sprint-01/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard) [![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/syarifuddin14okt-svg/make-fun-divisor-sprint-01/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

# Divisor Sum Sprint: Fastest Python

Writes sigma(X), the sum of all positive divisors, for each of up to 128
integers X below 2^62, reading `/input/<id>.in` and writing
`/output/<id>.out`.

## Approach

- Strip small prime factors (primes up to 97) by trial division.
- Deterministic Miller-Rabin for n < 2^64 (the seven known bases), so
  strong pseudoprimes and Carmichael numbers are judged exactly.
- Perfect squares are split with `isqrt` instead of Pollard rho.
- Remaining hard composites are factored together with a batch
  Pollard rho: one Brent sequence modulo the product of all of them,
  whose batched gcds reveal a factor of each number as its smallest
  prime factor's cycle closes -- roughly the steps the single hardest
  number needs, for all of them at once. A gcd window that catches
  every factor of a number is replayed step by step to isolate one;
  anything the batch leaves unresolved falls back to plain Brent
  Pollard rho (retrying with a new polynomial constant when a run
  ends without a factor, e.g. x^2 + 1 from some starts).
- sigma is multiplied out from the prime factorization in exact
  Python integers; repeated X values are cached.

## Complexity

Factoring dominates: about O(p^1/2) modular multiplications for the
smallest prime factor p of a hard composite, near-instant for primes,
smooth numbers and prime powers.

## Run

    python3 main.py

(with the test file in `/input` and the answer written to `/output`.)
