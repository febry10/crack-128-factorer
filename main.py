"""Crack 128 Big Numbers: fastest Python factorer.

Design: trial division by the primes below 1000, deterministic
Miller-Rabin (the 7 bases that decide every n < 2**64), perfect-power
checks (square / cube) before rho, a batch GCD across the case's
remainders, and Pollard rho with Brent's cycle search (gcd batched
every 128 steps).  All randomness comes from a splitmix64 stream
seeded deterministically from n, so two runs write identical bytes.

Usage: python3 -P -s main.py ; reads ONE case from
$MAKEFUN_INPUT_DIR/<id>.in (default /input) and writes
$MAKEFUN_OUTPUT_DIR/<id>.out (default /output).
"""

import os
from math import gcd, isqrt


# ------------------------------------------------------------------ sieve

def _sieve(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i:limit + 1:i] = b"\x00" * ((limit - i * i) // i + 1)
    return [i for i, v in enumerate(bs) if v]


_SMALL_PRIMES = _sieve(1000)
_ODD_PRIMES = _SMALL_PRIMES[1:]  # 3 .. 997

_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


# ------------------------------------------------------- Miller-Rabin

def _is_prime_td(n):
    """Deterministic Miller-Rabin for n < 2**64.

    Caller guarantees n > 1 and n coprime to every prime below 1000
    (true for every remainder handed down by trial division and for
    every factor rho splits off one).
    """
    d = n - 1
    s = (d & -d).bit_length() - 1  # trailing zero bits of n - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def is_prime(n):
    """Deterministic primality test for n < 2**64 (any n >= 0)."""
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
        if p * p > n:
            return True
    return _is_prime_td(n)


# ------------------------------------------------------------- splitmix64

class _SplitMix:
    __slots__ = ("s",)

    def __init__(self, seed):
        self.s = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        s = (self.s + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        self.s = s
        z = ((s ^ (s >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF


# ------------------------------------------------------------ Pollard rho

def _rho(n, rng):
    """One Brent rho attempt; returns a factor d with 1 < d <= n.

    Returns n when the attempt failed (caller retries with a fresh
    start); never returns 1.
    """
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    y = rng.next() % (n - 1) + 1
    c = rng.next() % (n - 1) + 1
    g = 1
    r = 1
    q = 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            lim = r - k
            if lim > 128:
                lim = 128
            for _ in range(lim):
                y = (y * y + c) % n
                q = (q * (x - y)) % n
            g = gcd(q, n)
            k += 128
        r <<= 1
        if r > (1 << 21):
            return n
    if g == n:
        # Backtrack one step at a time from the saved point.
        for _ in range(1 << 20):
            ys = (ys * ys + c) % n
            g = gcd(x - ys, n)
            if g > 1:
                break
        else:
            return n
    return g


def _icbrt(n):
    if n < 2:
        return n
    c = int(n ** (1.0 / 3.0))
    while (c + 1) ** 3 <= n:
        c += 1
    while c ** 3 > n:
        c -= 1
    return c


def _factor(n, out, rng):
    """Append the prime factors of n (> 1, coprime to primes < 1000)."""
    if n == 1:
        return
    if _is_prime_td(n):
        out.append(n)
        return
    r = isqrt(n)
    if r * r == n:
        _factor(r, out, rng)
        _factor(r, out, rng)
        return
    c = _icbrt(n)
    if c * c * c == n:
        _factor(c, out, rng)
        _factor(c, out, rng)
        _factor(c, out, rng)
        return
    d = n
    for _ in range(64):
        d = _rho(n, rng)
        if 1 < d < n:
            break
    if d <= 1 or d >= n:
        # Unreachable in practice (64 fresh rho starts); keep the
        # output well-formed rather than crashing the whole case.
        out.append(n)
        return
    _factor(d, out, rng)
    _factor(n // d, out, rng)


# ---------------------------------------------------------- trial division

def _trial_divide(n, out):
    """Strip factors 2 and primes < 1000; return the remainder."""
    while n & 1 == 0:
        out.append(2)
        n >>= 1
    for p in _ODD_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            out.append(p)
            n //= p
    return n


# ------------------------------------------------------------- whole case

def _factor_case(xs):
    cache = {}
    todo = {}
    rems = []
    for x in xs:
        if x in cache:
            continue
        if x <= 1:
            cache[x] = []
            continue
        facs = []
        r = _trial_divide(x, facs)
        todo[x] = (facs, r)
        if r > 1:
            rems.append(r)
    uniq = list(dict.fromkeys(rems))

    # Batch GCD: a prime factor shared by two remainders cracks both.
    splits = {}
    comp = [r for r in uniq if not _is_prime_td(r)]
    if len(comp) >= 2:
        for r in comp:
            prod = 1
            for s in uniq:
                if s != r:
                    prod = (prod * s) % r
            g = gcd(prod, r)
            if 1 < g < r:
                splits[r] = (g, r // g)

    def factor_rem(r, out):
        sp = splits.get(r)
        if sp is not None:
            factor_rem(sp[0], out)
            factor_rem(sp[1], out)
            return
        _factor(r, out, _SplitMix(r ^ 0xA0761D6478BD642F))

    for x, (facs, r) in todo.items():
        if r > 1:
            rem_facs = []
            factor_rem(r, rem_facs)
            facs.extend(rem_facs)
        facs.sort()
        cache[x] = facs
    return [cache[x] for x in xs]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(os.listdir(in_dir))
    if not names:
        return
    in_name = names[0]
    stem = in_name[:-3] if in_name.endswith(".in") else os.path.splitext(in_name)[0]
    with open(os.path.join(in_dir, in_name), "r") as f:
        data = f.read().split()
    if not data:
        return
    n = int(data[0])
    xs = [int(t) for t in data[1:1 + n]]
    lines = [" ".join(map(str, facs)) for facs in _factor_case(xs)]
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        if lines:
            f.write("\n".join(lines))
            f.write("\n")


if __name__ == "__main__":
    main()
