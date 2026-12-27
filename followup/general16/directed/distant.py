"""The two inward comparisons beyond the first two sites on a progression."""

from pathlib import Path
import json, sys
from math import comb, isqrt, factorial
from flint import fmpq as Q, fmpq_poly as P, fmpq_mat as Matrix, arb as A, ctx

ctx.prec = 128
home = Path(__file__).resolve().parent
angular = Path(sys.argv[1]) if __name__ == "__main__" and sys.argv[1:] else home / "angular.json"
r = json.loads(angular.read_text())
n = r["n"]
assert n in (8, 16) and r["denom"] == 10**17
ann = json.loads((home.parents[1] / "solo16/annulus/coefficients.json").read_text())
assert ann["a_1000"] == 965
x = P([0, 1])
w = P(ann["W_10000"])(x - Q(965, 1000)) / 10000
assert w.degree() <= 7 and min(ann["W_10000"]) >= 0
a = Q(136, 25)


# The expansion of H at the upper endpoint has positive coefficients in hi-r.
def lower(hi):
    value = A(2500000) * (-A(hi) * a).exp() / (A(hi) ** 7 * A(hi).sqrt())
    b = Q((value.lower() * 10**33).floor().unique_fmpz(), 10**33)
    assert 0 < b < value
    g = Q(1)
    f = P([0])
    for j in range(6):
        f += g * sum(a**k / factorial(k) * (hi - x) ** (k + j) for k in range(6 - j))
        g *= (15 + 2 * j) / (2 * hi * (j + 1))
    return f * b


def controls(f, l, h, d):
    p = f(l + x * (h - l))
    assert p.degree() <= d
    return [sum(p[j] * Q(comb(k, j), comb(d, j)) for j in range(k + 1)) for k in range(d + 1)]


def rectangle(f, l, h, depth=0):
    assert depth < 22, (l, h)
    B = [controls(p, l, h, 7) for p in f]
    if min(map(min, B)) > 0:
        return 1
    assert min(min(row[0], row[-1]) for row in B) > 0, (l, h)
    m = (l + h) / 2
    return rectangle(f, l, m, depth + 1) + rectangle(f, m, h, depth + 1)


def bound(i, p, l, h, depth=0):
    z = 6 / h
    assert z > Q(965, 1000)
    # The table is affine in the squared distance, applied at u=2rz.
    val = lower(h) * Q(55, 100)
    coeff = [controls(val * w[j] - p[j], l, h, 9) for j in range(8)]
    f = [P([row[k] for row in coeff]) for k in range(10)]
    try:
        return rectangle(f, z, 2)
    except AssertionError:
        assert depth < 18, (i, l, h, depth)
        b = (l + h) / 2
        return bound(i, p, l, b, depth + 1) + bound(i, p, b, h, depth + 1)


def check():
    count = 0
    for i in range(39 * n // 4, 12 * n):
        s = 10 + Q(i, n)
        t = s + Q(1, n)
        u = isqrt(int((s * 10**26).floor()))
        v = isqrt(int((t * 10**26).floor())) + 1
        l, h = Q(u, 10**13), Q(v, 10**13)
        assert l * l <= s < t <= h * h
        for pair in ((2, 0), (1, 1)):
            pol = []
            for j in range(8):
                A, B = r["odd" if j % 2 else "rows"][i : i + 2]
                f = A[j // 2] + (B[j // 2] - A[j // 2]) * n * (x * x - s)
                pol.append(f * (x / 4) ** j * pair[j % 2] / r["denom"])
            count += bound(i, pol, l, h)
    print("Both distant comparisons passed on", count, "rectangles")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    check()
