# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ryukaa853/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/ryukaa853/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor sums sigma(X) for up to 128 integers X < 2^62, in pure
Python 3.13 (standard library only), built for speed:

- prime factors below 1000 are extracted with chunked primorial gcds
  (one gcd per chunk of primes whose product fits in 62 bits) instead of
  trial division by every prime;
- primality is decided by deterministic Miller-Rabin for < 2^64, with
  smaller proven base sets for smaller inputs;
- large composite remainders get a Pollard p-1 stage whose exponentiation
  runs in C via `pow`, then Pollard-Brent rho with a step budget;
- remainders surviving the budget (the hard semiprimes) additionally get
  p-1 continued to lcm(1..5000) and a Williams p+1 Lucas test batched
  over several remainders through their product modulus, before Brent
  resumes from its saved state.

Everything is deterministic: fixed polynomial, fixed start, fixed bases,
so two runs write identical bytes.

## Run locally

The program reads the single `.in` file in `$MAKEFUN_INPUT_DIR`
(fallback `/input`): line 1 is N, then N lines each holding one X.
It writes sigma(X), one per line in input order, to the same-named
`.out` file in `$MAKEFUN_OUTPUT_DIR` (fallback `/output`).

```sh
mkdir -p /tmp/in /tmp/out
printf '3\n2\n12\n999999937\n' > /tmp/in/test.in
MAKEFUN_INPUT_DIR=/tmp/in MAKEFUN_OUTPUT_DIR=/tmp/out python3 -P -s main.py
cat /tmp/out/test.out
```

<sub>Entered on [make.fun](https://make.fun/?ref=8tc4hwe6&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
