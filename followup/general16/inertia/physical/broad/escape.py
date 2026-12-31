"""A positive quadrature on 42 new nodes with the same 84 moments."""

from robust import *
from flint import arb_mat, arb_poly


def quadrature():
    ctx.prec = 1800
    n = 42
    c = R.pi() ** 2 / 2
    pts = [ball(x) for x, m in model()]
    v = [ball(m) * (-ball(x) * c).exp() for x, m in model()]
    mom = []
    for i in range(2 * n):
        mom.append(sum(v))
        v = [u * x for u, x in zip(v, pts)]
    matrix = arb_mat([mom[i : i + n] for i in range(n)])
    rhs = arb_mat([[-x] for x in mom[n:]])
    z = matrix.solve(rhs)
    p = arb_poly([z[i, 0] for i in range(n)] + [1])
    dp = p.derivative()
    roots = []
    for hint in (here / "roots.txt").read_text().splitlines():
        x = R(hint)
        for i in range(8):
            x = (x - p(x) / dp(x)).mid()
        eps = R("1e-245")
        assert p(x - eps) * p(x + eps) < 0
        y = x + R(0, eps)
        assert y > 0 and y < 31 and (not roots or roots[-1] < y)
        assert all(abs(y - s) > R("1e-12") for s in pts)
        roots.append(y)
    assert len(roots) == n
    data = []
    for x in roots:
        # Synthetic division for p(t)/(t-x) with x enclosed.
        l = [R(1)]
        for i in range(n - 1, 0, -1):
            l.append(p[i] + x * l[-1])
        mass = sum(a * b for a, b in zip(mom, reversed(l))) / dp(x)
        assert mass > 0
        data.append((x, mass * (c * x).exp()))
    print("first frequencies", *[float(x) for x, m in data[:13]])
    print("last", float(data[-1][0]), "min mass", min(float(m) for x, m in data))
    for j in range(2 * n):
        assert abs(sum(m * x**j * (-c * x).exp() for x, m in data) / mom[j] - 1) < R("1e-140")
    return data


if __name__ == "__main__":
    assert __debug__
    _, _, _, base, costs = evaluate(False, maxcost=57)
    data = quadrature()
    offset, test = make_test(base, costs)
    score = offset + sum(test(s) * m for s, m in data)
    print("quadrature value", float(score))
    assert score < -2000000
    print("PASS")
