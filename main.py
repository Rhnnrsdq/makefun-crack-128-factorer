import os
from math import gcd, isqrt

# ---- small primes and primorial chunks -------------------------------------
TB = 1000                     # trial bound: every prime below TB is stripped
TB2 = TB * TB                 # a cofactor below TB2 with no factor < TB is prime
CHUNK = 24                    # primes per primorial chunk


def _sieve(limit):
    s = bytearray([1]) * (limit + 1)
    s[0] = s[1] = 0
    for i in range(2, isqrt(limit) + 1):
        if s[i]:
            s[i * i::i] = bytes(len(range(i * i, limit + 1, i)))
    return [i for i in range(3, limit + 1) if s[i]]   # odd primes only


_ODD = _sieve(TB - 1)
CHUNKS = []
for _i in range(0, len(_ODD), CHUNK):
    _ps = _ODD[_i:_i + CHUNK]
    _pr = 1
    for _p in _ps:
        _pr *= _p
    CHUNKS.append((_pr, _ps))
ALL = 1
for _pr, _ps in CHUNKS:
    ALL *= _pr

# Deterministic Miller-Rabin base sets.
# n < 3215031751: bases 2,3,5,7 are exact.
# n < 2^64: Sinclair's seven bases are exact (all < n in that branch).
B_SMALL = (2, 3, 5, 7)
B_BIG = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """n odd, n > TB2, no prime factor below TB."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    m = n - 1
    for a in (B_SMALL if n < 3215031751 else B_BIG):
        x = pow(a, d, n)
        if x == 1 or x == m:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == m:
                break
        else:
            return False
    return True


RHO_M = 128                   # batched gcd interval


def rho(n):
    """Return a nontrivial factor of odd composite n (not a perfect power)."""
    c = 1
    while True:
        y = 2
        r = 4                 # r, RHO_M multiples of 4: steps go in quads
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range((RHO_M if r - k > RHO_M else r - k) >> 2):
                    y1 = (y * y + c) % n
                    y2 = (y1 * y1 + c) % n
                    y3 = (y2 * y2 + c) % n
                    y = (y3 * y3 + c) % n
                    q = q * (x - y1) * (x - y2) * (x - y3) * (x - y) % n
                g = gcd(q, n)
                k += RHO_M
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1                # deterministic fallback ladder


def split_big(n, out):
    """Append prime factors of n (no factor below TB) to out."""
    stack = [n]
    while stack:
        n = stack.pop()
        if n < TB2 or is_prime(n):
            out.append(n)
            continue
        r = isqrt(n)
        if r * r == n:
            stack.append(r)
            stack.append(r)
            continue
        c = int(round(n ** (1.0 / 3.0)))
        for t in (c - 1, c, c + 1):
            if t * t * t == n:
                stack += (t, t, t)
                break
        else:
            d = rho(n)
            stack.append(d)
            stack.append(n // d)


def factor(x):
    out = []
    if not x & 1:
        t = (x & -x).bit_length() - 1
        out += [2] * t
        x >>= t
    g = gcd(x, ALL)
    if g > 1:
        for pr, ps in CHUNKS:
            if g % pr and gcd(g, pr) == 1:
                continue
            for p in ps:
                if g % p == 0:
                    g //= p
                    x //= p
                    out.append(p)
                    while x % p == 0:
                        x //= p
                        out.append(p)
            if g == 1:
                break
    if x > 1:
        if x < TB2:
            out.append(x)
        else:
            split_big(x, out)
    out.sort()
    return ' '.join(map(str, out))


def main():
    ind = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    outd = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    name = [f for f in os.listdir(ind) if f.endswith('.in')][0]
    with open(os.path.join(ind, name), 'rb') as f:
        tok = f.read().split()
    n = int(tok[0])
    cache = {}
    lines = []
    for t in tok[1:n + 1]:
        s = cache.get(t)
        if s is None:
            s = cache[t] = factor(int(t))
        lines.append(s)
    os.makedirs(outd, exist_ok=True)
    with open(os.path.join(outd, name[:-3] + '.out'), 'w') as f:
        f.write('\n'.join(lines) + '\n')


main()
