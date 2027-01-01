"""Integer tensor Bernstein test for pairs, triples and cap multipliers."""

from functools import cache
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from math import comb, lcm, prod, gcd
from collections import Counter
import os, sys
from law import zones, read, gram, b, bet, j


def clear(a):
    d = lcm(*(q.denominator for q in a))
    z = [int(q * d) for q in a]
    k = gcd(*z)
    return z if k <= 1 else [v // k for v in z]


@cache
def lagrange(n, l, r):
    # Scaled matrix carrying values on 0,...,n into Bernstein coefficients
    # over [l,r]. For one point we simply carry along the sampled value.
    rows = []
    for i in range(n + 1):
        a = [Q(1)]
        for t in range(n + 1):
            if t == i:
                continue
            u, v = Q(l - t, i - t), Q(r - t, i - t)
            a = [u * x + v * y for x, y in zip(a + [0], [0] + a)]
        rows.append([x / comb(n, k) for k, x in enumerate(a)])
    C = clear([x for row in rows for x in row])
    return tuple(tuple(C[i * (n + 1) + k] for i in range(n + 1)) for k in range(n + 1))


@cache
def bisect(n, h):
    if not h:
        return tuple(tuple(comb(i, j) << (n - i) for j in range(n + 1)) for i in range(n + 1))
    return tuple(
        tuple(comb(n - i, j - i) << i if j >= i else 0 for j in range(n + 1)) for i in range(n + 1)
    )


# Tensor entries use lexicographic order, last index varying fastest.
def apply(a, M, k):
    n = len(M)
    count = n * k
    out = []
    rows = [[(i * k, c) for i, c in enumerate(row) if c] for row in M]
    for base in range(0, len(a), count):
        for row in rows:
            out.extend(sum(a[p + i] * c for i, c in row) for p in range(base, base + k))
    return out


def tensor(values, ds, intervals):
    c = clear(list(values))
    assert len(c) == prod(n + 1 for n in ds)
    m = len(c)
    for n, (l, r) in zip(ds, intervals):
        m //= n + 1
        if n > 0:
            c = apply(c, lagrange(n, l, r), m)
    return c


def controls(ds, box, func):
    axes = [range(d + 1) if d else [l] for d, (l, r) in zip(ds, box)]
    return tensor((func(*x) for x in product(*axes)), ds, box)


def split(a, ds, i, h):
    return apply(a, bisect(ds[i], h), prod(d + 1 for d in ds[i + 1 :]))


def piece(box, i, h):
    l, r = box[i]
    m = Q(l + r, 2)
    return box[:i] + (((m, r) if h else (l, m)),) + box[i + 1 :]


def verify_pair(F, i):
    d = 2 * (max(F.B) + 5)
    box = (zones[i],)
    pair = lambda t: F.pair(i, t)
    g = lambda t: pair(t) + F.D * 6 * bet(t)
    h = lambda t: Q(3, 4) * t * j(t)
    R0 = lambda t: Q(109, 10)
    R1 = lambda t: Q(371, 10) * b(t) * (1 + Q(69, 100) * (t - Q(9, 10))) ** 4
    prices = (
        [pair]
        if i != 3
        else [g]
        + [lambda t, R=R: g(t) ** 2 - 4 * F.D**2 * b(t) * bet(t) * h(t) * R(t) for R in [R0, R1]]
    )

    def sign(test, n):
        n = n if i != 4 else 0
        stack = [(box, 0, [controls((n,), box, fun) for fun in test])]
        count = 0
        while stack:
            w, k, C = stack.pop()
            count += 1
            if any(max(A) <= 0 for A in C):
                continue
            if k >= 28:
                raise ArithmeticError(("pair", i, w, list(map(max, C))))
            for t in (0, 1):
                stack.append((piece(w, 0, t), k + 1, [split(A, (n,), 0, t) for A in C]))
        return count

    return sign(prices, d * 2), sign([lambda t: -F.mark(i, t)], max(F.B))


def corners(a, ds):
    return [a[i] for i in corner_indices(ds)]


@cache
def corner_indices(ds):
    c = [0]
    for n in ds:
        c = [j * (n + 1) + k for j in c for k in ([0, n] if n else [0])]
    return c


def verify_triple(F, types, verbose=False):
    box = tuple(zones[i] for i in types)
    ds = tuple((F.B[1] + 5, F.B[1] + 5, F.B[2] + 5, F.B[0] + 5, 0)[i] for i in types)
    gd = tuple(2 if d else 0 for d in ds)
    gramblock = controls(gd, box, gram)
    stat = Counter()
    if max(gramblock) < 0:
        return [], stat
    vals = controls(ds, box, lambda *x: F.triple(tuple(zip(types, x))))
    stack = [(box, [0] * 3, vals, gramblock)]
    lost = []
    while stack:
        W, D, A, G = stack.pop()
        stat["count"] += 1
        if max(G) < 0:
            stat["outside"] += 1
            continue
        if max(A) <= 0:
            stat["sign"] += 1
            continue
        if verbose:
            H = corners(A, ds)
            J = corners(G, gd)
            if any(u > 0 and v >= 0 for u, v in zip(H, J)):
                pts = product(*[p if d else p[:1] for p, d in zip(W, ds)])
                for y, a, c in zip(pts, H, J):
                    if a > 0 and c >= 0:
                        val = F.triple(tuple(zip(types, y)))
                        assert val > 0 and gram(*y) >= 0
                        lost.append((types, tuple(map(float, y)), float(val / F.D)))
                continue
        if max(D) >= 20 or stat["count"] > 100000:
            lost.append((types, W, None))
            if stat["count"] > 100000:
                break
            continue
        # Bisect a longest nondegenerate interval.
        i = max(range(3), key=lambda j: W[j][1] - W[j][0])
        assert ds[i]
        V = D.copy()
        V[i] += 1
        for h in (0, 1):
            T = split(G, gd, i, h)
            if max(T) < 0:
                stat["outside"] += 1
                continue
            stack.append((piece(W, i, h), V, split(A, ds, i, h), T))
    return lost, stat


def main(file, mode):
    F = read(file)
    print(
        "basis",
        F.B,
        "scale bits",
        F.D.bit_length(),
        "positive definite and equalities checked",
        flush=True,
    )
    for i in range(5):
        print("pairs", i, verify_pair(F, i))
    failures = []
    total = Counter()
    for box in combinations_with_replacement(range(5), 3):
        lost, stat = verify_triple(F, box, True)
        total.update(stat)
        failures.extend(lost)
        print("cell", box, dict(stat), "failures", len(lost), lost[:1], flush=True)
    print("total", dict(total), "failures", len(failures), flush=True)
    if mode and failures:
        import json

        with open(mode, "w") as f:
            json.dump(failures, f, default=str)
    assert not failures
    print("All checks passed")


if __name__ == "__main__":
    main(sys.argv[1], os.getenv("REPORT"))
