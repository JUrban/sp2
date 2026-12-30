"""Independent subdivision of the mixed bounds, cycling the axes."""

from pathlib import Path
import sys
import numpy as np

assert __debug__


def halves(a, k):
    b = np.moveaxis(a, k, 0)
    left, right = np.empty_like(b), np.empty_like(b)
    for i in range(len(b)):
        left[i] = b[0]
        right[-1 - i] = b[-1]
        b = (b[:-1] + b[1:] + 1) // 2
    return (np.moveaxis(x, 0, k) for x in (left, right))


def done(a, g):
    if a.max() < 0:
        return True
    if g is None or g.min() >= 0:
        return False
    if g.max() < 0:
        return True
    ok = a >= 0
    if (g[ok] >= 0).any():
        return False
    # max mandatory multiplier and min allowed, compared by integer products
    num, den = 0, 1
    for b, c in zip(a[ok].tolist(), -g[ok].astype(object)):
        c = int(c)
        if b * den >= num * c:
            num, den = b, c
    active = g > 0
    return all(-b * den > c * num for b, c in zip(a[active].tolist(), g[active].tolist()))


def visit(a, g, h=0):
    if done(a, g):
        return 1, h
    assert h < 90
    k = h % 3
    c, d = halves(a, k)
    i, j = (None, None) if g is None else halves(g, k)
    x, u = visit(c, i, h + 1)
    y, v = visit(d, j, h + 1)
    return 1 + x + y, max(u, v)


if __name__ == "__main__":
    line, *vals = Path(sys.argv[1]).read_text().splitlines()
    *shape, flag, scale = map(int, line.split())
    assert len(shape) == 3 and len(vals) == flag + 1
    T = [np.array(list(map(int, v.split())), dtype=np.int64).reshape(shape) for v in vals]
    assert all(t.max() <= 1 << 60 and t.min() >= -(1 << 60) for t in T)
    print("cells and depth", *visit(T[0], T[1] if flag else None), "PASS")
