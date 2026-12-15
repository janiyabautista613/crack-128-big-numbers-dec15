# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/janiyabautista613/crack-128-big-numbers-dec15/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/janiyabautista613/crack-128-big-numbers-dec15/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the make.fun bounty
[u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb):
factor up to 128 integers, each between 2 and 2^62 - 1, into primes in
non-decreasing order, fastest pure-Python program wins.

`main.py` reads the sole `.in` file from `MAKEFUN_INPUT_DIR` (default
`/input`) and writes the matching `.out` file to `MAKEFUN_OUTPUT_DIR`
(default `/output`), one line of space-separated prime factors per input.

## How it is fast

- **Small factors by gcd, not trial division.** One `gcd` against the
  product of the primes below 1000 finds every small prime factor at
  once; a second set of chunk gcds does the same for prime factors in
  [1000, 10000). Only the primes that actually divide the number are
  ever trial-divided.
- **Deterministic Miller-Rabin with size-adaptive bases.** Three bases
  below 4.76e9, five below 1.16e12, and the known seven-base set that
  decides every integer below 2^64 above that. Strong pseudoprimes and
  Carmichael numbers are judged correctly.
- **Perfect squares** are split with `isqrt` instead of rho.
- **Pollard-Brent rho** with batched gcds (two differences per modular
  multiply of the batch product, unrolled inner loops) does the bulk
  of the hard factoring.
- **Pollard p-1 interludes.** If rho survives its early rounds, the
  smallest factor is probably large, so p-1 stages (B = 1500, then
  B = 6000 after more rho) get a chance to crack it through
  C-implemented modular exponentiation before rho resumes. The
  schedule was tuned on synthetic semiprimes: it cuts hard
  31-bit-by-31-bit semiprime time by roughly a quarter against rho
  alone, and costs almost nothing on easier numbers.
- Duplicate inputs are answered from a cache.

## Local results

All four public examples pass. On this machine (Python 3.12, including
interpreter startup) the full 128-number example runs in about 65 ms
and the 89-number practice example in about 85 ms, against a 750 ms
per-case cap. Against a reference-style implementation (trial division
below 1000, seven-base Miller-Rabin, plain Brent rho) on synthetic
hidden-test-style mixes, this entry is about 1.1-1.4x faster, and far
faster on prime powers thanks to the square check.

## Tests

```sh
python3 test_main.py
```

## License

MIT
