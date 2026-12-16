# Divisor Sum Sprint: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rizalarkana77/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rizalarkana77/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact `sigma(X)` — the sum of all positive divisors — for up to 128
integers below `2^62`, in pure Python 3.13 standard library, built for
one thing: the smallest CPU time once every test passes.

## Why it is fast

Factorisation is the whole game, so each stage removes work from the
next, cheapest first:

1. **Batched trial division.** Every prime below 10000 is packed into
   ~1024-bit primorial chunks. One C-level `gcd` per chunk replaces
   hundreds of Python-level modulo operations; only a chunk with a
   nontrivial gcd is scanned prime by prime. Smooth composites and
   small factors are stripped almost for free, and hard numbers pay
   only a handful of gcds instead of 1229 trial divisions.
2. **Perfect-square shortcut.** `math.isqrt` (C speed) catches squares
   of large primes before they ever reach Pollard's rho.
3. **Deterministic Miller-Rabin for `n < 2^64`** with Sinclair's seven
   bases — exact, no probabilistic doubt, and the modular
   exponentiations run in C through built-in `pow`. Primes near
   `2^62` are confirmed in microseconds.
4. **Pollard's rho with Brent's cycle search and batched gcd** (one
   gcd per 256 steps) for the remaining hard composites. The worst
   hidden case — semiprimes with both factors above `2^28` — factors
   in milliseconds. The polynomial choice is deterministic, so timing
   is reproducible run after run.
5. **No wasted work anywhere else:** duplicate inputs are answered
   from a cache, the input file is parsed with a single `split`/`map`,
   and the output is joined and written in one call.

## Verified locally

- Brute-force agreement for every `X` in `2..499`.
- Exact results on constructed hard cases: semiprimes with both
  factors near `2^31`, semiprimes with a factor near `2^28`, the prime
  `4611686018427387847` just below `2^62`, prime squares and cubes,
  `2^61`, `3^38`, and smooth composites — each checked against the
  closed-form sigma from its known factorisation.
- A synthetic worst case of 128 numbers (7 hardest semiprimes, 11 more
  hard semiprimes, 60 primes near `2^62`, powers and smooth numbers)
  completes in ~0.26 s locally — comfortably inside the 1.4 s limit,
  with the seven hardest semiprimes taking ~0.13 s of that.

## Usage

Reads the single `.in` file in `/input` (first line `N`, then `N`
integers) and writes one `sigma(X)` per line to `/output/<id>.out`.

```bash
python3 main.py
```

## License

MIT — see [LICENSE](LICENSE).
