"""Direct Walsh transform on one block at a time, then invert."""

import json
from itertools import product
from pathlib import Path
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")


def walsh(a):
    s = 1
    while s < len(a):
        for i in range(0, len(a), 2 * s):
            for j in range(i, i + s):
                x, y = a[j], a[j + s]
                a[j], a[j + s] = x + y, x - y
        s *= 2


@lru_cache(None)
def kernel(m):
    # Rows are physical orbits and columns are sets of actual frequencies.
    r = 1 << m
    out = []
    for h in range(m + 2):
        a = [0] * (2 * r)
        for t in range(2 * r):
            j = (t % r).bit_count() or (m + 1) * (t >= r)
            a[t] = int(j == h)
        walsh(a)
        v = [a[(1 << k) - 1] for k in range(m + 1)] + [a[r]]
        for x, y in enumerate(a):
            k = m + 1 if x >= r else x.bit_count()
            assert y == v[k]
        out.append(v)
    # Reuse the same transform for inversion of physical orbit functions.
    back = []
    for h in range(m + 2):
        a = [int(x.bit_count() == h) for x in range(r)] + [int(h == m + 1)] * r
        walsh(a)
        back.append([a[(1 << i) - 1] for i in range(m + 1)] + [a[r]])
    return tuple(zip(*out)), tuple(zip(*back))


def apply(d, k, op, axis):
    out = {}
    for i in d:
        out[i] = sum(op[i[axis]][z] * d[i[:axis] + (z,) + i[axis + 1 :]] for z in range(k + 2))
    return out


def confirm(m, v):
    n = len(m)
    base = (0,) * n
    R = list(product(*(range(k + 2) for k in m)))
    assert len(v) == len(R)
    g = dict(zip(R, v))
    for t in R:
        g[t] *= 1 << sum(1 for i, j in zip(m, t) if j in (0, i + 1))
    f = g.copy()
    for a, k in enumerate(m):
        f = apply(f, k, kernel(k)[0], a)
    fx = f.copy()
    for a, k in enumerate(m):
        fx = apply(fx, k, kernel(k)[1], a)
    assert fx[base] > 0 and f[base] * (1 << (n + 4)) == fx[base]
    assert all(fx[t] >= 0 and fx[t] == (g[t] << (16 + n)) for t in R)
    if n == 2:
        assert fx[(0, m[1] + 1)]
        if m[0] == 8:
            assert fx[(9, 0)]
        else:
            assert all(fx[p] for p in R if p[0] % 2 and p[0] < 5 and sum(p) != 8)
    good = []
    for t in R:
        bits = [p for p, k in zip(t, m) if p != k + 1]
        h = 16 - sum(k for p, k in zip(t, m) if p != k + 1)
        if sum(bits) * 4 + h < 16:
            continue
        assert f[t] <= 0
        if not f[t]:
            good.append(t)
            assert h in (0, 4, 8, 12, 16)
            if n == 2 and h > 0 and h < 16 and (h == 8 or h == 12):
                assert (h + 4 * sum(bits)) % 8 == 0
    print(m, "transform/inversion passed, allowed zeros", len(good))


def main():
    rows = json.loads(Path(__file__).with_name("tables.json").read_text())
    seen = set()
    for m, v in rows:
        k = tuple(m)
        assert k == tuple(sorted(k)) and sum(k) == 16 and min(k) > 0
        assert k not in seen and k != (4, 4, 8)
        seen.add(k)
        confirm(k, v)
    assert len(seen) == 22 and all(len(k) == 3 for k in seen - {(4, 12), (8, 8)})
    print("All checks passed")


if __name__ == "__main__":
    main()
