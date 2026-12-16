# Divisor Sum Sprint: sigma(X) for up to 128 integers X <= 2^62 - 1.
# Pipeline: small-prime sieve by gcd -> deterministic Miller-Rabin
# -> perfect-power check -> Pollard-Brent rho (constant retry) -> product.
import os
from math import gcd, isqrt

# ---- small primes below 1000, and their product for a one-call gcd test ----
SMALL_LIMIT = 1000
_sieve = bytearray([1]) * SMALL_LIMIT
_sieve[0] = _sieve[1] = 0
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i::_i] = bytearray(len(range(_i * _i, SMALL_LIMIT, _i)))
SMALL_PRIMES = [i for i in range(SMALL_LIMIT) if _sieve[i]]
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p
SMALL_SQ = SMALL_LIMIT * SMALL_LIMIT

# bases deciding every n < 2^64 (Jim Sinclair's set)
MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
MR_BASES_32 = (2, 7, 61)  # decides every n < 4,759,123,141


def is_prime(n):
    """Deterministic Miller-Rabin for odd n > SMALL_LIMIT, n < 2^64."""
    d = n - 1
    s = 0
    while not d & 1:
        d >>= 1
        s += 1
    nm1 = n - 1
    for a in (MR_BASES_32 if n < 4759123141 else MR_BASES_64):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def rho(n):
    """Pollard-Brent: a nontrivial factor of odd composite n (not a prime power
    trap: retries with a new constant whenever the cycle closes)."""
    c = 1
    while True:
        y = 2
        x = 2
        q = 1
        g = 1
        r = 1
        m = 128
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            # backtrack one step at a time from the saved point
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def iroot(n, k):
    r = round(n ** (1.0 / k))
    for t in (r - 1, r, r + 1):
        if t > 0 and t ** k == n:
            return t
    return 0


def split_large(n, out):
    """Factor n > 1 whose prime factors all exceed SMALL_LIMIT into out (dict)."""
    if n < SMALL_SQ or is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        sub = {}
        split_large(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    r = iroot(n, 3)
    if r:
        sub = {}
        split_large(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 3 * e
        return
    d = rho(n)
    split_large(d, out)
    split_large(n // d, out)


def sigma(n):
    total = 1
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in SMALL_PRIMES:
            if g % p == 0:
                pk = p
                n //= p
                while n % p == 0:
                    n //= p
                    pk *= p
                total *= (pk * p - 1) // (p - 1)
                g //= p
                if g == 1:
                    break
    if n > 1:
        fac = {}
        split_large(n, fac)
        for p, e in fac.items():
            total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    for name in os.listdir(in_dir):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read().split()
        count = int(data[0])
        answers = [str(sigma(int(x))) for x in data[1:1 + count]]
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write("\n".join(answers) + "\n")


main()
