"""Second check of the weight increase under projection."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from proof import *


def strict(p, l, r):
    assert p(l) == 0 or p(r) == 0
    for t in (l, r):
        while p(t) == 0 and p:
            a, b = divmod(p, x - t if t == l else t - x)
            assert not b
            p = a
    assert p
    if p.degree() == 0:
        assert p[0] > 0
    else:
        negative(-p, l, r)


def repeat(d, T1):
    if d < 16:
        h = build(d)["f"]
        g = h / harmonic(d, h)[0]
    else:
        g = sum(v * z for v, z in zip(ROOT, basis(16, 13), strict=True)) / ROOT[0]
    a = q(s(d))
    m = R(1, 2)
    assert min(g(x + a).coeffs()[1:]) >= 0
    w = a + (1 - a) * (x / 12 - x * x / 312)
    e = q(Q(1, 26)) * 25 * 2 * (a - w(1) ** 2) / (1 - a * a)
    assert 0 < e < 1 and g(a) <= 0
    p = g(w) - g(a)
    A = 2 * p(m)
    if d == 11:
        strict(x * p(1) - p, 0, 1)
        assert p(1) < 1 and p(1) * q(H[d]) < T1
    else:
        strict(A * x - p, 0, m)
        strict(A * x * (1 + e * (2 * x - 1)) - p, m, 1)
        assert A * q(H[d - 1]) < T1
    print(d, T1, "PASS")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    for d, t in enumerate([34, 42, 96, 206, 543, 5427], 11):
        repeat(d, t)
