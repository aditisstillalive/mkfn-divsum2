# Divisor Sum Sprint: sigma(X) for up to 128 integers X <= 2^62 - 1.
#
# Pipeline
#   1. small-prime sieve: one gcd with the product of the primes < 1000
#   2. classify each leftover: prime (deterministic Miller-Rabin), exact
#      square / cube / fifth power, or a hard composite
#   3. CRT rho cohorts: up to POOL hard composites run Pollard-Brent in ONE
#      shared big-integer sequence y -> y^2 + C (mod N), N their product and
#      C = c_j (mod n_j) by CRT. Residues mod each member are its own rho
#      walk, so one Python-level step serves the whole cohort, and the shared
#      Brent schedule skips products in its advance half. Members leave as
#      they split (N shrinks); a walk that closes with no factor is requeued
#      with the next constant.
#   4. sigma as the product of (p^(e+1) - 1) / (p - 1), in exact integers.
import os
from math import gcd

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
SMALL_SQ = SMALL_LIMIT * SMALL_LIMIT  # a leftover below this is prime

MR_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)  # all n < 2^64
MR_BASES_32 = (2, 7, 61)  # all n < 4,759,123,141

POOL = 6     # members sharing one CRT rho sequence
CHUNK = 64   # rho steps between gcd checks (even)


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


def iroot(n, k):
    """Exact integer k-th root of n, or 0."""
    r = round(n ** (1.0 / k))
    for t in (r - 1, r, r + 1):
        if t > 0 and t ** k == n:
            return t
    return 0


class Factorizer:
    """Splits leftovers (all prime factors > SMALL_LIMIT) into primes."""

    def __init__(self):
        self.primes = set()
        self.split = {}      # composite -> (a, b) with a * b == composite
        self.seen = set()
        self.queue = []      # (composite, c) waiting for the rho pool

    def classify(self, m):
        if m in self.seen:
            return
        self.seen.add(m)
        if m < SMALL_SQ or is_prime(m):
            self.primes.add(m)
            return
        for k in (2, 3, 5):
            r = iroot(m, k)
            if r:
                self.split[m] = (r, m // r)
                self.classify(r)
                self.classify(m // r)
                return
        self.queue.append((m, 1))

    def found(self, n, d, c):
        """Record a rho result for member n: d is the gcd it produced."""
        if 1 < d < n:
            self.split[n] = (d, n // d)
            self.classify(d)
            self.classify(n // d)
        else:  # cycle closed with no proper factor: new constant
            self.queue.append((n, c + 1))

    def run_pool(self):
        """Feed the queue to rho cohorts of up to POOL members."""
        queue = self.queue
        qi = 0
        while qi < len(queue):
            # members must be pairwise coprime so the CRT constant exists;
            # a shared factor between two of them splits both for free
            batch = []
            while len(batch) < POOL and qi < len(queue):
                n, c = queue[qi]
                qi += 1
                for i, (a, ca) in enumerate(batch):
                    d = gcd(a, n)
                    if d == 1:
                        continue
                    if d == n:          # n divides a: split a, keep n queued
                        del batch[i]
                        self.found(a, n, ca)
                        queue.append((n, c))
                    else:               # d < n: split n now
                        self.found(n, d, c)
                        if d < a:
                            del batch[i]
                            self.found(a, d, ca)
                    break
                else:
                    batch.append((n, c))
            if batch:
                self.cohort(batch)

    def cohort(self, members):
        """Pollard-Brent on all members at once: one sequence modulo the
        product N, the constant C picked by CRT so C = c_j (mod n_j).  The
        Brent schedule (x saved at r, r steps skipped, r steps compared) is
        shared, so the skipped half costs no products for anyone."""
        N = 1
        C = 0
        for n, c in members:
            if N == 1:
                C = c
            elif (C - c) % n:
                C += N * ((c - C) * pow(N, -1, n) % n)
            N *= n
        y = 3
        q = 1
        r = 1
        while members:
            x = y
            for _ in range(r):
                y = (y * y + C) % N
            k = 0
            while k < r:
                ys = y
                s = r - k if r - k < CHUNK else CHUNK
                k += s
                if s & 1:
                    y = (y * y + C) % N
                    q = q * (x - y) % N
                for _ in range(s >> 1):
                    a = (y * y + C) % N
                    y = (a * a + C) % N
                    q = q * (x - a) * (x - y) % N
                g = gcd(q, N)
                if g == 1:
                    continue
                keep = []
                for m in members:
                    n = m[0]
                    d = gcd(g, n)
                    if d == 1:
                        keep.append(m)
                        continue
                    if d == n:  # replay this chunk for this member alone
                        cn = C % n
                        z = ys % n
                        xn = x % n
                        for _ in range(s):
                            z = (z * z + cn) % n
                            d = gcd(xn - z, n)
                            if d != 1:
                                break
                    self.found(n, d, m[1])
                members = keep
                if not members:
                    return
                N = 1
                for m in members:
                    N *= m[0]
                y %= N
                x %= N
                C %= N
                q %= N
            r <<= 1

    def exponents(self, m, out, e=1):
        if m in self.primes:
            out[m] = out.get(m, 0) + e
        else:
            a, b = self.split[m]
            self.exponents(a, out, e)
            self.exponents(b, out, e)


def strip_small(n):
    """Divide out primes < SMALL_LIMIT: (their sigma factor, leftover)."""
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
    return total, n


def sigmas(values):
    fz = Factorizer()
    parts = []
    for x in values:
        t, m = strip_small(x)
        parts.append((t, m))
        if m > 1:
            fz.classify(m)
    fz.run_pool()
    out = []
    for t, m in parts:
        if m > 1:
            exps = {}
            fz.exponents(m, exps)
            for p, e in exps.items():
                t *= (p ** (e + 1) - 1) // (p - 1)
        out.append(t)
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    for name in os.listdir(in_dir):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read().split()
        count = int(data[0])
        answers = sigmas([int(x) for x in data[1:1 + count]])
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write("\n".join(map(str, answers)) + "\n")


main()
