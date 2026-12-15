import math
import random

import main


def naive(n):
    out = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


def check(n):
    fac = main.factor(n)
    assert math.prod(fac) == n, (n, fac)
    assert fac == sorted(fac), (n, fac)
    for p in fac:
        assert main.is_prime(p), (n, fac)
    return fac


def run():
    for n in range(2, 5000):
        assert main.factor(n) == naive(n), n
    known = {
        360: [2, 2, 2, 3, 3, 5],
        999999937: [999999937],
        1000000016000000063: [1000000007, 1000000009],
        4611686018427387903: [3, 715827883, 2147483647],
        4611686018427387847: [4611686018427387847],
        2047: [23, 89],
        3215031751: [151, 751, 28351],
        561: [3, 11, 17],
        3825123056546413051: [149491, 747451, 34233211],
        999999937 ** 2: [999999937, 999999937],
        2 ** 61: [2] * 61,
        3 ** 39: [3] * 39,
    }
    for n, expected in known.items():
        assert main.factor(n) == expected, n
    rng = random.Random(20261215)
    primes = [2, 3, 5, 7, 11, 13, 1009, 10007, 999983, 1000003,
              999999937, 1000000007, 2147483647, 2305843009213693951]
    for _ in range(200):
        n = 1
        for _ in range(rng.randint(1, 5)):
            p = rng.choice(primes)
            if n * p > 4611686018427387903:
                break
            n *= p
        if n >= 2:
            check(n)
    for _ in range(50):
        check(rng.randint(2, 4611686018427387903))
    print("all tests passed")


if __name__ == "__main__":
    run()
