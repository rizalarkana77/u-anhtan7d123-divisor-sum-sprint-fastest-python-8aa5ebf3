# SPDX-License-Identifier: MIT
"""sigma(X) = sum of positive divisors, for up to 128 integers X < 2^62.

Speed plan (the whole input must finish well inside 1.4 s, and passing
entries are ranked by CPU time):

1. Trial division by every prime below 10000, but batched: the primes
   are grouped into ~1024-bit primorial chunks, so one C-level gcd per
   chunk replaces hundreds of Python-level modulo operations. Only a
   chunk whose gcd is nontrivial is scanned prime by prime.
2. A perfect-square check (math.isqrt, C speed) so squares of large
   primes never reach Pollard's rho.
3. Deterministic Miller-Rabin for n < 2^64 (Sinclair's 7 bases); the
   modular exponentiations run in C via built-in pow.
4. Pollard's rho with Brent's cycle search and batched gcd (one gcd
   per 256 steps) for the remaining hard composites -- semiprimes with
   both factors above 2^28 are the worst case and take milliseconds.
5. Duplicate inputs are answered from a cache; input is parsed with a
   single split/map and output joined in one write.
"""
import os
from math import gcd, isqrt

# --- sieve primes below 10000 and pack them into primorial chunks ---
_lim = 10000
_sieve = bytearray(b"\x01") * _lim
for _i in range(2, 100):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
CHUNKS = []  # list of (product, [primes in chunk])
_prod, _group = 1, []
for _p in range(2, _lim):
    if _sieve[_p]:
        _prod *= _p
        _group.append(_p)
        if _prod.bit_length() > 1024:
            CHUNKS.append((_prod, _group))
            _prod, _group = 1, []
if _group:
    CHUNKS.append((_prod, _group))
del _sieve, _prod, _group, _p, _i, _lim

# Deterministic Miller-Rabin bases for n < 2^64.
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic for n < 2^64. Caller guarantees gcd(n, small) == 1
    or n > 10000, so no small-prime pre-check is needed here."""
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n-1
    d >>= s
    for a in BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rho(n, seed):
    """One nontrivial factor of composite n (Brent + batched gcd).

    seed only varies the polynomial/start on retry, deterministically,
    so behaviour is reproducible and no RNG state is paid for.
    """
    _gcd = gcd
    while True:
        y = 2 + seed
        c = 1 + seed
        m, g, r = 256, 1, 1
        x = ys = 0
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = m if m < r - k else r - k
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = _gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = _gcd(x - ys, n)
        if g != n:
            return g
        seed += 1


def factor(n, out):
    """Add prime factorisation of n (coprime to all primes < 10000,
    or n == 1) into dict out."""
    if n == 1:
        return
    if n < 100_000_000:  # no factor <= 10000 => prime
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    d = rho(n, 0)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac = {}
    n = x
    for prod, primes in CHUNKS:
        if n == 1:
            break
        if gcd(n, prod) == 1:
            continue
        for p in primes:
            if p * p > n:
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                if n == 1:
                    break
    if n > 1:
        # Every chunk was gcd-tested, so n is coprime to all primes
        # below 10000 -- unless a scan stopped early on p*p > n, in
        # which case n < 1e8 and prime. Either way: n < 1e8 means n is
        # prime (a composite coprime to primes < 10000 exceeds 1e8),
        # and larger n goes to Miller-Rabin / Pollard rho.
        if n < 100_000_000:
            fac[n] = fac.get(n, 0) + 1
        else:
            factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    name = next(f for f in os.listdir("/input") if f.endswith(".in"))
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1 : 1 + nums[0]]:
        v = cache.get(x)
        if v is None:
            v = cache[x] = sigma(x)
        lines.append(str(v))
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
