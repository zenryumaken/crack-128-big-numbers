# crack-128-big-numbers

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zenryumaken/crack-128-big-numbers/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/zenryumaken/crack-128-big-numbers/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

The fastest exact prime factorer for up to 128 integers below 2^62, in
pure Python 3.13 (standard library only).

## Run it

```sh
python3 main.py
```

It reads the only file in `/input` (`<id>.in`) and writes `/output/<id>.out`,
or `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` when those are set. Standard
input is never read and standard output is never used in grading.

Input: line 1 is `N` (1 to 128), then `N` lines each holding one integer
`X` with `2 <= X <= 4611686018427387903`. Output: one line per `X`, its
prime factors in non-decreasing order, repeated with multiplicity,
separated by single spaces.

## How it wins

Three stages, each pushing the work into C big-integer operations:

1. **Batch primorial strip.** The product of all primes up to 10,000 is
   reduced against every input at once through a remainder tree over the
   inputs' product tree, so one pass of `gcd` finds every small prime
   factor of every number. Repeated small factors are peeled off the
   cofactor layer by layer with cheap 62-bit gcds.
2. **Deterministic Miller-Rabin.** Tiered bases for small `n`, and
   Sinclair's seven bases (proven for all `n < 2^64`) above that, so
   primes near 2^62 and strong pseudoprimes to small bases are both
   classified exactly. Perfect squares split via `isqrt` first.
3. **CRT-packed Pollard-Brent.** Up to eight remaining composites share
   one polynomial `x^2 + c` and one packed modulus (their product), so
   each big-integer step advances every lane at once. Anchor differences
   accumulate into a single product, tested with one gcd per 64 steps;
   a lane that splits is removed and the rest repack onto the smaller
   modulus, preserving their Brent state.

Input is read with `os.read`, output written with `os.write`, and the
process exits with `os._exit(0)` so interpreter shutdown is not timed.
