"""Independent checks for n=2. Pad all lists and enumerate actual outer prices."""

from itertools import combinations_with_replacement, product
from pathlib import Path
import runpy

v = runpy.run_path(str(Path(__file__).resolve().parents[3] / "half" / "verify.py"))
s = v["scale"]
steps = v["steps"]


def layer(k, limit):
    n = 2 * k * k

    def clear(t):
        return (1000 * t) ** 2 < n * (s * limit) ** 2

    assert clear(19 * s)
    lists = 0
    reruns = 0
    for g in range(1, 7):
        for r in range(9):
            for t in range(9):
                U = v["table"](n, r, g, t)
                for j in range(t + 1):
                    l = g + j
                    if k < next(i for i in range(1, 17) if i * i * 2 * 4**l >= 256) or (
                        (l == 1 and k < 8) or (l == 2 and k < 4)
                    ):
                        U[j] = min(U[j], 128 * s // 2**l)
                R = s * (r + 2)
                if clear(U[0] + (t + 2) * s // 2 + R):
                    continue
                for xs in combinations_with_replacement(steps, t + 1):
                    lists += 1
                    f = U[0]
                    q = 0
                    e = s // (2 * xs[0])
                    for j, x in enumerate(xs):
                        q += x * s // 2
                        e += s // (2 * x)
                        if x < 32:
                            f = min(f, max(x * s, U[j + 1] + q))
                    f = max(2 * s, f + e)
                    if clear(f + R):
                        continue
                    if not r:
                        assert clear(f - (-4 * s * s // f))
                        continue
                    for ys in combinations_with_replacement(steps, r + 1):
                        reruns += 1
                        c = f if ys[-1] == 32 else min(f, s * sum(ys))
                        z = s // (2 * ys[0]) + sum(s // y for y in ys)
                        assert clear(c + z), (k, g, r, t, xs, ys)
    print("index, inner and outer reruns", k, lists, reruns)


def signed():
    # Projectivized singular labels outside L, one or both orientations.
    line = ((1, 0), (0, 1), (1, 1), (1, -1))
    cells = list(product(range(3), line))

    def dot(i, j):
        a, (u, v) = cells[abs(i) - 1]
        b, (x, y) = cells[abs(j) - 1]
        return (a - b) * (u * y - v * x) * (1 if i * j > 0 else -1) % 3

    for sign in (1, 2):

        def extend(P):
            if not P:
                return 0
            x = P[0]
            Q = [y for y in P if abs(x) != abs(y) and dot(x, y) != sign]
            return max(1 + extend(Q), extend(P[1:]))

        m = extend([i * j for i in range(1, 13) for j in (1, -1)])
        assert m <= 7
        print("sign, projective maximum", sign, m)


if __name__ == "__main__":
    signed()
    for k, target in [(1, 15358), (3, 11000), (5, 11000), (7, 11000), (9, 10100)]:
        layer(k, target)
