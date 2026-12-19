# Divisor Sum Sprint: Fastest Python

Exact divisor sums sigma(X) for up to 128 integers below 2^62.
Small primes are stripped with one primorial gcd, perfect squares
collapse to their root, primality uses deterministic Miller-Rabin
tiers for the range, medium composites fall to a capped Brent rho
screen, and the remaining hard composites are factored together by
a CRT-packed Brent walk: iterating x^2 + 1 modulo the product of a
group projects to the same walk modulo each member, with stride-2
gcd sampling and members removed as their factors surface.
Standard library only; reads the sole `/input/<id>.in` and writes
exact answers to `/output/<id>.out`.

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/hioraeriska/divisor-sum-sprint-v4/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/hioraeriska/divisor-sum-sprint-v4/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Entry for the [Divisor Sum Sprint bounty on make.fun](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).
