"""Exact mean degree test on a 16-dimensional contact sphere."""

from fractions import Fraction
import sys, json
from pathlib import Path
from flint import fmpq as Q, fmpq_poly as P


def zonal(t, b, n):
    y = [1 + 0 * t, t]
    for j in range(1, len(b)):
        y.append(((2 * j + n - 2) * t * y[-1] - j * y[-2]) / (n - 2 + j))
    return sum(x * z for x, z in zip(b, y[1:], strict=True))


t = P([0, 1])


def check(p, l, r, d=0):
    assert p(l) > 0 and p(r) > 0 and d < 64, (l, r, p(l), p(r))
    w = p(l + t * (r - l))
    if min(P(w.coeffs()[::-1])(t + 1).coeffs()) >= 0:
        return 1
    mid = (l + r) / 2
    return check(p, l, mid, d + 1) + check(p, mid, r, d + 1)


def cap(t):
    yield -Q(1, 2), -Q(1, 3), 1, 1
    for j in range(3, 16):
        yield -Q(1, j), -Q(1, j + 1), j - 1, 1
    yield -Q(1, 16), Q(0), 15, 1
    yield Q(0), Q(1, 3), 14 * (1 + t) * (2 + 19 * t), 1 + 4 * t - 10 * t * t
    yield Q(1, 3), Q(1, 2), 28 * (1 + t) * (1 + 18 * t), 1 + 6 * t - 8 * t * t


def verify(N, h, k, data):
    D = 10**11
    assert len(data) == 15 and min(data) >= 0
    b = data[:8]
    c = data[8:13]
    a, eta = data[13:]
    assert N > 0 or eta == 0
    F = eta - zonal(t, b, 16)
    H = a + zonal((4 * t - 1) / 3, c, 15)
    leaves = check(F, Q(-1), Q(1, 2))
    for l, r, u, v in cap(t):
        leaves += check(v * F - u * H, l, r)
    edge = D + sum(c) + (1 - 2 * h) * a
    val = F(Q(1, 2)) - edge
    assert val > 0 and val > 210 * H(Q(1, 2))
    K = Q(sum(b) + a * h * h + (N - 1) * eta, D)
    print("N", N, "h", h, "bound", K, "strictly below", k, "intervals", leaves, flush=True)
    assert K < Q(str(Fraction(k)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for dat in json.loads(Path(__file__).with_name("rates.json").read_text()):
        verify(*dat)
