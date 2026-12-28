"""Independent replay of the pair filtering and positive kernel evaluation.
No call to patterns.py, matrices.py or the optimization code.
"""

from functools import lru_cache as memo
from fractions import Fraction
from itertools import product
from collections import defaultdict
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertions")
U = 10**7
# length of the marked set, axis, marked coordinates,
# unmarked coordinates, radii for entries, error norm.
data = [
    (15, 4694071, 3444471, 0, 20000, 0, 180000),
    (5, 6110122, 4860522, 2110522, 16100, 16100, 95000),
    (1, 6701606, 10702006, 1702006, 120000, 20000, 330000),
    (15, 8009081, 3009481, 0, 20000, 0, 180000),
    (14, 8098206, 3098606, 0, 20000, 41000, 180000),
    (2, 11150483, 6150883, 0, 20000, 96000, 360000),
]
bands = [
    (10000, 10008),
    (15892, 16108),
    (19992, 20018),
    (21242, 21258),
    (23992, 24008),
    (24992, 25008),
    (28092, 28408),
    (30992, 31208),
    (36792, 40008),
]


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def get(i, x, t):
    count, a, b, c, r, s, h = data[i]
    assert sum(x) == count
    col = [(a, 1, 0)]
    for m, y in zip(x, t):
        u, d = (b, r) if m else (c, s)
        col.append((y * u, y if u else 0, d))
    return list(zip(*col))


def keep(i, j, x, y, t):
    p, u, d = get(i, x, [1] * 15)
    q, v, e = get(j, y, t)
    a = dot(u, p)
    b = dot(v, q)
    assert a > 0 and b > 0
    m = dot(u, q) * b
    n = dot(v, p) * a
    w = a * b
    # Compare twice the scaled distances. Everything is integral.
    z1 = data[i][-1] + 33960
    z2 = data[j][-1] + 33960
    err = 2 * w * (z1 * z2 + 800 * U)
    err += abs(m) * (z1 * z1 + 810 * U) + abs(n) * (z2 * z2 + 810 * U)
    err += 2 * dot(d, [abs(w * q[r] - m * p[r]) for r in range(16)])
    err += 2 * dot(e, [abs(w * p[r] - n * q[r]) for r in range(16)])

    def gap(r, s):
        return abs((w * q[r] - m * p[r]) * p[s] + (w * p[r] - n * q[r]) * q[s])

    # Each quadratic remainder carries the inverse norm factor 1/(1-g).
    # Add a little extra by widening the entire interval with 1.003.
    err = 1003 * err * (U // 1000)
    err += 810 * gap(0, 0) + 1620 * sum(gap(r, s) for r in range(1, 16) for s in range(1, 16))
    val = 2 * w * U * (2 * U**2 - dot(p, q))
    scale = 2 * w * U * U * 1000
    return any(val + err >= scale * l and val - err <= scale * r for l, r in bands)


@memo(None)
def slots(n, r):
    a, b, c, d = n
    if r == 0:
        return 1
    total = 0
    if a * d:
        total += a * d * slots((a - 1, b, c, d - 1), r - 1)
    if b * c:
        total -= b * c * slots((a, b - 1, c - 1, d), r - 1)
    return total


def subs(t):
    v = [1]
    for e in t:
        v = [u + e * w for u, w in zip(v + [0], [0] + v)]
    return [(i, x) for i, x in enumerate(v) if x]


@memo(None)
def entry(i, j, N, K):
    a, b, c, d = K
    rest = tuple(x - y for x, y in zip(N, K))
    m = sum(K)
    val = 0
    for (r, s), R in blocks[m].items():
        y = slots(K, r) * slots(rest, s)
        if not y:
            continue
        val += y * dot(R[i, a + b], R[j, a + c])
    return val


def value(i, j, N, D):
    ans = 0
    for z in product(*(subs([-1] * d + [1] * (n - d)) for n, d in zip(N, D))):
        k = tuple(x for x, y in z)
        v = entry(i, j, N, k)
        for x, y in z:
            v *= y
        ans += v
    return ans


blocks = defaultdict(dict)
for (m, r, s), raw in json.loads(Path(__file__).with_name("points.json").read_text()):
    labels = []
    for i, (l, *_) in enumerate(data):
        for a in range(l + 1):
            if r <= a <= m - r and s <= l - a <= 15 - m - s:
                labels.append((i, a))
    assert all(len(v) == len(labels) and all(type(x) is int for x in v) for v in raw)
    blocks[m][r, s] = dict(zip(labels, zip(*raw)))


def check():
    diag = []
    off = []
    for i, (a, *_) in enumerate(data):
        diag.append(value(i, i, (a, 0, 0, 15 - a), (0, 0, 0, 0)))
        for j, (b, *_) in enumerate(data):
            for k in range(min(a, b) + 1):
                N = (k, a - k, b - k, 15 - a - b + k)
                if min(N) < 0:
                    continue
                x = [1] * a + [0] * (15 - a)
                y = [1] * k + [0] * (a - k) + [1] * (b - k) + [0] * N[3]
                for D in product(*(range(n + 1) for n in N)):
                    t = []
                    for d, n in zip(D, N):
                        t.extend([1] * (n - d) + [-1] * d)
                    if keep(i, j, x, y, t):
                        off.append(value(i, j, N, D))
    x = max(diag)
    y = -max(off)
    print("Ordered patterns", len(off))
    assert y > 0 and x < 99 * y
    print("Upper bound", Fraction(x + y, y))
    print("PASS at most 99 extra points")


if __name__ == "__main__":
    check()
