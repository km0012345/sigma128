"""Sigma(X), sum of positive divisors, for up to 128 X below 2^62.

One gcd against the primorial of the primes below 1000 strips small
factors; exact square checks, deterministic Miller-Rabin for 64-bit
integers (Sinclair's bases) and Pollard-Brent rho factor the rest.
Reads /input/<id>.in, writes /output/<id>.out (stdin/stdout locally).
"""
import os
import sys
from math import gcd, isqrt, prod

# Primes below 1000 and their product, for batch trial division.
_sieve = bytearray(1000)
PRIMES = []
for _i in range(2, 1000):
    if not _sieve[_i]:
        PRIMES.append(_i)
        _sieve[_i * _i:: _i] = b"\1" * len(_sieve[_i * _i:: _i])
PRIMORIAL = prod(PRIMES)


def is_prime(n):
    """Exact primality for n < 2^64 (n has no factor below 1000)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a < 2:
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


def rho(n):
    """A nontrivial factor of composite n, by Pollard-Brent search."""
    c = 1
    while True:
        y = x = ys = 2
        q = g = r = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1  # this polynomial cycled whole; try another constant


def factor(n, factors):
    """Factor n (coprime to primes below 1000) into the dict."""
    stack = [(n, 1)]
    while stack:
        n, mult = stack.pop()
        if n == 1:
            continue
        root = isqrt(n)
        if root * root == n:
            stack.append((root, mult * 2))
        elif is_prime(n):
            factors[n] = factors.get(n, 0) + mult
        else:
            d = rho(n)
            stack.append((d, mult))
            stack.append((n // d, mult))


def sigma(x):
    factors = {}
    n = x
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES:
            if g % p == 0:
                exponent = 0
                while n % p == 0:
                    n //= p
                    exponent += 1
                factors[p] = exponent
                g //= p
                if g == 1:
                    break
    if n > 1:
        factor(n, factors)
    result = 1
    for p, exponent in factors.items():
        result *= (p ** (exponent + 1) - 1) // (p - 1)
    return result


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    try:
        names = [e.name for e in os.scandir(in_dir) if e.name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as handle:
            data = handle.read()
    else:
        data = sys.stdin.buffer.read()
    numbers = list(map(int, data.split()))
    cache = {}
    answers = []
    for x in numbers[1:1 + numbers[0]] if numbers else []:
        if x not in cache:
            cache[x] = sigma(x)
        answers.append(str(cache[x]))
    text = "\n".join(answers) + "\n" if answers else ""
    if names:
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as handle:
            handle.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
