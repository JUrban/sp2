"""Compare a direct fourfold average to the period-lattice formula in dimension 1."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, lcm


@lru_cache(None)
def cyclotomic(n):
    p = [-1] + [0] * (n - 1) + [1]
    for k in range(1, n):
        if n % k:
            continue
        p, r = divide(p, cyclotomic(k))
        assert not any(r)
    return tuple(p)


def divide(p, h):
    assert h[-1] == 1
    r = list(p)
    q = [0] * (len(p) - len(h) + 1)
    for i in reversed(range(len(q))):
        q[i] = r[-1]
        for j, c in enumerate(h):
            r[i + j] -= c * q[i]
        assert r.pop() == 0
    return q, r


def scalar(p):
    _, r = divide(p, cyclotomic(len(p)))
    assert not any(r[1:])
    return r[0]


def check(A, p, a, b):
    # X=A+pZ, t=a/b, K=(b/(ap))Z. Direct average mod lcm(p,b).
    n = len(A)
    m = lcm(p, b)
    N = n * m // p
    residues = Counter(x % b for x in range(m) if x % p in A)
    D = [0] * b
    for x, r in residues.items():
        for y, s in residues.items():
            D[(x - y) % b] += r * s
    assert sum(D) == N * N
    h = [0] * b
    for u, r in enumerate(D):
        for v, s in enumerate(D):
            h[a * u * v % b] += r * s
    direct = [0] * m
    for i, c in enumerate(h):
        direct[i * (m // b)] = c * n * n * b  # denominator N^4 p^2 a
    den = N**4 * p * p * a
    # Independent calculation from the full periods by expanding |F|^2.
    I = a * p * p // gcd(b, p * p)
    W = lcm(I, p)
    other = [0] * m
    off = [0] * p
    for i in range(W):
        w = Q(b * i, a * p)
        P = 0 if w.denominator != 1 else sum((x + int(w)) % p in A for x in A)
        assert (P == n) == (i % I == 0)
        for x in A:
            for y in A:
                index = (x - y) * i % p
                other[index * (m // p)] += P
                if i % I:
                    off[index] += 1
    # Compare as elements of Q(zeta_m), since the individual averages
    # can have irrational values, even in a one-dimensional cyclic example.
    err = [c * W * n * n - d * den for c, d in zip(direct, other)]
    assert not any(divide(err, cyclotomic(m))[1])
    reduced = divide(direct, cyclotomic(m))[1]
    rational = not any(reduced[1:])
    assert (rational and reduced[0] == den) == (I == 1)
    if I > 1:
        assert Q(scalar(off), W) >= Q(1, 2)
        if rational and Q(reduced[0], den) == 1 - Q(1, 2 * n * n):
            return n
    return None


def main():
    hits = Counter()
    for p in range(1, 10):
        for i in range(1, 1 << p, 2):
            A = {x for x in range(p) if (i >> x) & 1}
            if any({(x + y) % p for y in A} == A for x in range(1, p)):
                continue
            for b in range(1, 13):
                for a in range(1, 3):
                    if gcd(a, b) == 1:
                        hits[check(A, p, a, b)] += 1
            hits[check(A, p, 1, p * p)] += 1
            if p % 2 == 0:
                hits[check(A, p, 1, p * p // 2)] += 1
    print("full-period examples", sum(hits.values()))
    del hits[None]
    print("gap equality counts by number of sites", dict(sorted(hits.items())))
    assert all(hits[n] for n in (1, 3, 5, 7))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
