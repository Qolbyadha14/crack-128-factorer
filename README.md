# crack-128-factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Qolbyadha14/crack-128-factorer/rank.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Qolbyadha14/crack-128-factorer/reward.svg)](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Fast prime factorisation for make.fun's Crack 128 Big Numbers bounty: reads up to 128 integers (each below 2^62) from `/input/<id>.in` and writes each number's prime factors, in non-decreasing order, to `/output/<id>.out`. Lowest CPU time wins.

Method: small factors are stripped only when a primorial gcd says one is present, primality is decided by the deterministic seven-base Miller-Rabin test for numbers below 2^64 (so strong pseudoprimes and Carmichael numbers are still factored), perfect squares and cubes and very close factor pairs are caught directly, and everything else is split with Brent's Pollard rho using batched gcds and fixed deterministic polynomials. Python 3.13, standard library only, deterministic, no network.
