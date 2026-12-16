"""Divisor Sum Sprint: sigma(X) for up to 128 integers X < 2^62.

Pipeline per number (duplicates cached):
  1. strip prime factors below 1000 with one primorial gcd,
  2. perfect-square / perfect-cube shortcut on the cofactor,
  3. deterministic Miller-Rabin for < 2^64 (size-tiered bases),
  4. a short Fermat probe for products of two close primes, then
     Pollard-Brent rho with batched gcd for the remaining composites,
     retrying with the next polynomial constant if a cycle closes
     without splitting.
Sigma is the product of (p^(e+1) - 1) / (p - 1) over prime powers,
in exact Python integers (answers can exceed 2^64).

I/O: the grader mounts one case at /input/<id>.in and expects
/output/<id>.out (MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR override the
directories under the local process driver).  With no input directory
present the program falls back to stdin/stdout for local testing.
Everything is deterministic: fixed rho starts and constants.
"""

import os
from math import cbrt, gcd, isqrt

# Primes below 1000, generated once at import by a tiny sieve.
def _primes_below(limit):
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


_SMALL = _primes_below(1000)
# Product of the primes below 1000: one gcd against it tells whether n
# has any prime factor below 1000, and if so g holds each such prime
# once, which is far cheaper to split than trial-dividing n itself.
_PRIMORIAL = 1
for _p in _SMALL:
    _PRIMORIAL *= _p
del _p

# Deterministic Miller-Rabin base sets by size.  The small tiers are the
# classic thresholds for the first prime bases; the last set (Sinclair's)
# decides every n < 2^64, hence every n in range (< 2^62).
_MR_TIERS = (
    (2047, (2,)),
    (1373653, (2, 3)),
    (9080191, (2, 3, 5)),
    (3215031751, (2, 3, 5, 7)),
    (2152302898747, (2, 3, 5, 7, 11)),
    (3474749660383, (2, 3, 5, 7, 11, 13)),
)
_MR_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64 (n odd, no factor <= 1000
    is assumed only for speed; correctness does not rely on it)."""
    if n < 2:
        return False
    for bound, bases in _MR_TIERS:
        if n < bound:
            break
    else:
        bases = _MR_BIG
    d = n - 1
    s = (d & -d).bit_length() - 1  # exponent of 2 in n - 1
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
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


def _rho(n):
    """One nontrivial factor of composite n via Pollard-Brent.

    Batched gcd every 64 steps.  Starts at x^2 + 3 rather than the
    classic x^2 + 1 from 2, whose cycle closes without a factor on
    some inputs; if a polynomial still closes without splitting n,
    retry with the next constant.
    """
    c = 3
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 2
        while g == 1:
            x = y
            i = r
            while i >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 4
            while i:
                y = (y * y + c) % n
                i -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 64 if r - k > 64 else r - k
                q = 1
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g != n:
            return g
        # Both factors landed in one batch (or the cycle closed):
        # replay the last batch step by step.
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # x^2 + c closed without a factor; try the next c


def _factor_into(n, out):
    """Add the prime factorization of n (> 1, no prime factor <= 1000)
    into dict out: prime -> exponent."""
    if n == 1:
        return
    # Perfect powers first: a square/cube root is far cheaper than rho
    # on p^2 / p^3, and exponents just scale.
    root = isqrt(n)
    if root * root == n:
        sub = {}
        _factor_into(root, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    if n > 10 ** 6:
        # cbrt on a float is accurate to far below 1 at this size
        # (root < 2^21), so rounding lands on the exact root if any.
        r = round(cbrt(n))
        if r * r * r == n:
            sub = {}
            _factor_into(r, sub)
            for p, e in sub.items():
                out[p] = out.get(p, 0) + 3 * e
            return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    # Fermat probe: a product of two close primes (the kind a float
    # square root mistakes for a square) splits within a few steps of
    # isqrt(n), where rho would need ~sqrt(p) steps.  Sixteen probes
    # cost microseconds on ordinary composites.
    a = root
    b2 = a * a - n
    for _ in range(16):
        a += 1
        b2 += 2 * a - 1
        b = isqrt(b2)
        if b * b == b2 and a - b > 1:
            _factor_into(a - b, out)
            _factor_into(a + b, out)
            return
    d = _rho(n)
    _factor_into(d, out)
    _factor_into(n // d, out)


def sigma(n):
    """Sum of all positive divisors of n (2 <= n < 2^62)."""
    factors = {}
    m = n
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        # g is the product of the distinct prime factors of n below
        # 1000; split g (usually tiny) instead of trial-dividing n.
        rest = g
        for p in _SMALL:
            if p * p > rest:
                break
            if rest % p == 0:
                rest //= p
                e = 0
                while m % p == 0:
                    m //= p
                    e += 1
                factors[p] = e
        if rest > 1:
            # One prime factor below 1000 left over.
            e = 0
            while m % rest == 0:
                m //= rest
                e += 1
            factors[rest] = e
    if m > 1:
        if m < 1000000:
            # No factor <= 1000 and m < 1000^2: m itself is prime.
            factors[m] = factors.get(m, 0) + 1
        else:
            _factor_into(m, factors)
    result = 1
    for p, e in factors.items():
        # 1 + p + ... + p^e, exact at any size.
        result *= (pow(p, e + 1) - 1) // (p - 1)
    return result


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1 : 1 + count]:
        ans = cache.get(x)
        if ans is None:
            ans = sigma(x)
            cache[x] = ans
        lines.append(str(ans))
    return ("\n".join(lines) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    if os.path.isdir(in_dir):
        for entry in sorted(os.listdir(in_dir)):
            if entry.endswith(".in"):
                name = entry
                break
    if name is None:
        # Local fallback: stdin -> stdout.
        import sys

        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    out_path = os.path.join(out_dir, name[:-3] + ".out")
    with open(out_path, "wb") as fh:
        fh.write(solve(data))


if __name__ == "__main__":
    main()
