import os
import sys
from math import gcd, isqrt

# Small primes for trial division.  Pollard-Brent finds any factor above
# this range quickly (its cost grows with sqrt(smallest factor)), so a
# longer trial-division table would cost more CPU than it saves.
_SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
          53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
# Products of two halves of _SMALL: one C-level gcd against each product
# tells us whether any prime in that half can divide n, letting prime and
# hard-semiprime inputs skip the Python-level trial loop entirely.
_PROD_A = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37
_PROD_B = 41 * 43 * 47 * 53 * 59 * 61 * 67 * 71 * 73 * 79 * 83 * 89 * 97
# Deterministic Miller-Rabin bases for every n < 2**64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2**64 (n odd, no small factor)."""
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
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


def rho(n):
    """One nontrivial factor of composite n via Brent's Pollard rho.

    Deterministic: fixed starting value and polynomial constants tried in
    order, gcd batched over blocks of 128 steps.
    """
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = ys = 0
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
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # Batch overshot: replay the last block step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1  # unlucky polynomial for this n; try the next constant


def factor_into(n, out):
    """Append the prime factors of n (unsorted) to out."""
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            out.append(m)
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append(r)
            stack.append(r)
            continue
        # Perfect cube (prime cubes are a named test kind): the float
        # cube root lands within a few units, so check its neighbours.
        c = round(m ** (1.0 / 3.0))
        for cand in (c - 2, c - 1, c, c + 1, c + 2):
            if cand > 1 and cand * cand * cand == m:
                stack.extend((cand, cand, cand))
                break
        else:
            # A few Fermat steps catch two very close prime factors
            # (like the brief's 1000000007 * 1000000009) for ~nothing.
            a = r + 1
            b2 = a * a - m
            d = 0
            for _ in range(16):
                b = isqrt(b2)
                if b * b == b2:
                    d = a - b
                    break
                b2 += 2 * a + 1
                a += 1
            if not d:
                d = rho(m)
            stack.append(d)
            stack.append(m // d)
            continue


def factor_line(x):
    """Space-separated prime factors of x in non-decreasing order."""
    out = []
    n = x
    # Strip small factors, but only scan a half of the table when the
    # primorial gcd says a factor from that half is actually present.
    if gcd(n, _PROD_A) > 1:
        for p in _SMALL[:12]:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    if n > 1 and gcd(n, _PROD_B) > 1:
        for p in _SMALL[12:]:
            if p * p > n:
                break
            while n % p == 0:
                out.append(p)
                n //= p
            if n == 1:
                break
    if n > 1:
        factor_into(n, out)
        out.sort()
    return " ".join(map(str, out))


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    data = None
    out_path = None
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        out_path = os.path.join(out_dir, name[:-3] + ".out")
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    count = nums[0]
    cache = {}
    lines = []
    for x in nums[1:1 + count]:
        line = cache.get(x)
        if line is None:
            line = factor_line(x)
            cache[x] = line
        lines.append(line)
    text = "\n".join(lines) + "\n"
    if out_path is None:
        sys.stdout.write(text)
    else:
        with open(out_path, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
