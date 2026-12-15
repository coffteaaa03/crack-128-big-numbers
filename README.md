# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun bounty](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/coffteaaa03/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/coffteaaa03/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![license](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Entry for the [make.fun](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) bounty "Crack 128 Big Numbers: Fastest Python Factorer": read the only file in `/input` (N up to 128 integers, each below 2^62), write each number's prime factors in non-decreasing order with multiplicity to `/output`, one line per number. Least CPU time among entries that pass every hidden test wins.

## How it works

`main.py` is a single stdlib-only Python program tuned for the stated test mix (few hard semiprimes, many prime / smooth / small-factor cases):

- Duplicate inputs factor once.
- Small factors up to 1000 are stripped with one gcd against the primorial of primes ≤ 1000 per number.
- Perfect squares and cubes split directly; a few Fermat steps catch close-factor semiprimes.
- Primality is exact below 2^64: size-adaptive deterministic Miller–Rabin for smaller values, Baillie–PSW (strong base-2 plus strong Lucas with Selfridge parameters) above that, so strong-pseudoprime and Carmichael traps are rejected.
- Composite cores are factored by Pollard–Brent rho with batched gcd and unrolled inner loops. Up to four cores share one walk packed by CRT (one iteration advances every residue), and unsolved cores regroup with their walk state preserved after early splits.
- Pollard p−1 stages (lcm exponents 500, then extensions to 2000 and 5000, embedded as literals) run only after short rho budgets, so medium factors never pay for the expensive stages while hard semiprimes with smooth p−1 split early.

## Run

```sh
python3 -P -s main.py
```

Reads the single `/input/<id>.in` file and writes `/output/<id>.out`.
