import os
from math import gcd

# Deterministic Miller-Rabin bases for n < 3,317,044,064,679,887,385,961,981
# (covers every X here, X < 2^62) plus Brent's Pollard rho for the hard
# semiprimes. Small factors are stripped first with one gcd against a
# primorial, so smooth numbers never reach rho.
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
PRIMORIAL = 614889782588491410  # product of the primes up to 47


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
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
    # Brent cycle search with batched gcd; deterministic seed ladder.
    if n % 2 == 0:
        return 2
    y = 2
    c = 1
    while True:
        g = 1
        r = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = r - k
                if lim > 32:
                    lim = 32
                for _ in range(lim):
                    y = (y * y + c) % n
                    q *= x - y
                g = gcd(q % n, n)
                k += 32
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1
        y = c + 1


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    # Perfect-square shortcut: rho is slow to split p^2 for large p.
    r = int(n ** 0.5)
    while r * r > n:
        r -= 1
    while (r + 1) * (r + 1) <= n:
        r += 1
    if r * r == n:
        factor(r, out)
        factor(r, out)
        return
    d = rho(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    if x == 1:
        return 1
    fac = []
    g = gcd(x, PRIMORIAL)
    while g > 1:
        for p in SMALL:
            if g % p == 0:
                while x % p == 0:
                    x //= p
                    fac.append(p)
        if x == 1:
            break
        g = gcd(x, PRIMORIAL)
    if x > 1:
        factor(x, fac)
    fac.sort()
    total = 1
    i = 0
    while i < len(fac):
        p = fac[i]
        term = 1
        power = 1
        while i < len(fac) and fac[i] == p:
            power *= p
            term += power
            i += 1
        total *= term
    return total


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    n = nums[0]
    cache = {}
    out = []
    for x in nums[1:1 + n]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        out.append(str(v))
    stem = name[:-3] if name.endswith(".in") else name.rsplit(".", 1)[0]
    with open("/output/" + stem + ".out", "w") as f:
        f.write(chr(10).join(out) + chr(10))


main()
