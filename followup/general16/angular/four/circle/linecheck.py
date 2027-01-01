"""Projective four-point tables. Integral verification by Casimir descent."""

import sys
from pathlib import Path
from itertools import permutations, product
from collections import Counter
import json

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import paired

if not __debug__:
    raise RuntimeError("Enable assertions")


def read(path):
    d = json.loads(Path(path).read_text())
    N, B, t = d["N"], d["den"], d["values"]
    assert isinstance(B, int) and isinstance(N, int) and N >= 4
    assert t == sorted(set(t), reverse=True) and B > 0
    assert all(type(x) is int and 0 <= 2 * x <= B for x in t)
    Q = Counter()
    for *v, w in d["entries"]:
        assert len(v) == 6 and type(w) is int and w > 0
        assert all(type(x) is int and abs(x) in t for x in v)
        a, b, c, d, e, f = v
        R = B * B - a * a
        s = B * R - B * (b * b + c * c) + 2 * a * b * c
        u = B * R - B * (d * d + e * e) + 2 * a * d * e
        z = f * R - B * (b * d + c * e) + a * (b * e + c * d)
        assert s > 0 and s * u > z * z
        G = [[B, a, b, d], [a, B, c, e], [b, c, B, f], [d, e, f, B]]
        for x, y, z, o in permutations(range(4)):
            i, j, k, l, m, n = G[x][y], G[x][z], G[y][z], G[x][o], G[y][o], G[z][o]
            for h, g, r in product((-1, 1), repeat=3):
                Q[h * i, g * j, h * g * k, r * l, h * r * m, g * r * n] += w
    assert Q
    print(
        "line count",
        N,
        "angular count",
        2 * N,
        "labelled",
        len(Q),
        "total",
        sum(Q.values()),
        flush=True,
    )
    return N, B, t, Q


def frame_data(N, B, t, Q):
    # Choose line orientations with positive pair product, leaving
    # zero-product orientations untouched. At a shared endpoint the
    # sign of the other endpoint is independent for each zero label.
    m = len(t)
    C = [[Counter() for _ in t] for _ in t]

    def plus(i, j, a, b, c, d, w):
        if i > j:
            return
        x = a + b + c + d
        y = a - b + c - d
        z = a + b - c - d
        v = a - b - c + d
        if y < 0:
            y, v = -y, -v
        if z < 0:
            z, v = -z, -v
        if y == 0 or z == 0:
            v = abs(v)
        C[i][j][x, y, z, v] += w

    for (a, b, c, d, e, f), w in Q.items():
        i, j, h = t.index(abs(a)), t.index(abs(b)), t.index(abs(f))
        x = -1 if a < 0 else 1
        y = -1 if b < 0 else 1
        z = -1 if f < 0 else 1
        plus(i, i, B, abs(a), abs(a), B, 2 * w)
        plus(i, j, B, abs(b), abs(a), x * y * c, 4 * (N - 2) * w)
        plus(i, h, b, z * d, x * c, x * z * e, (N - 2) * (N - 3) * w)
    return N, B, t, C


if __name__ == "__main__":
    D = int(sys.argv[1])
    for name in sys.argv[2:]:
        data = read(name)
        paired.check(name, D, line_data=frame_data(*data))
