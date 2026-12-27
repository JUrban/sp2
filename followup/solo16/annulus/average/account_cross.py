"""Final energy calculation by monotonicity in U with rational arithmetic."""

from fractions import Fraction as R
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "defects"))
import crosscheck as D
from cross import at, invert, mul

limits = D.values("""
3.26 6.816 .66
3.30 6.872 2.4
3.32 6.901 4
3.35 6.946 7
3.40 7.025 15
3.47 7.143 37
3.50 7.197 62
3.55 7.291 100
3.60 7.390 156
3.625 7.442 195
3.70 7.605 275
3.80 7.844 420
4 8.396 0
""")
new = D.values("""
3.30 -.88 42.37 2.339 .363 .0150
3.40 -.90 33.65 2.60 .350 .016
""")


def comparisons():
    D.shell(new[0], directory=here)
    D.shell(new[1], original=True)
    p = invert(15, mul([3, 1], D.odd), 4)
    assert min(p) >= 0 and p[0] * 3180**2 > 3180 * 2 * sum(p[::2]) + R("5.1") * 32 * 4320
    lam = 1 + R(1, 10**13)
    assert lam * 3180 * (1960 + 32) * 31 < R(".91") * 2160 * 10**5
    newprice = (
        R(".116")
        + R(".009")
        + R(".35")
        + R(".026")
        + R(".194")
        + R("1.5") * R(".127")
        + R(".215") / 2
        + R(".0084")
    )
    high = R("2.75") * R("6.6") * 41
    assert (newprice * 4320 + R(".024") * 64 + high) * lam < 4320 * R("1.18")
    assert R("3.34") * 32 + 310 < 420
    for X, y, h in limits[:-1]:
        assert (
            32 * R("3.34") + 270 * R("5.66") + 6 * at(D.odd, X) / (X + R("2.828")) <= 270 * y < 2160
        )
    print("New tables, mark costs and endpoints passed")


def smaller():
    c = D.values("0 1.7326 0 2.1049 26.3333 32.0657 7.6")[0]
    f = D.plus(*(D.scale(v, D.zonal(16, j, 4, False)) for j, v in enumerate(c)))
    assert sum(c) < 70 and max(at(f, x) for x in [0, 1, 2]) < R(".29")
    for x in [-4, -3, -2]:
        p = D.plus([R(".29") - int(x == -2)], D.scale(-1, f))
        D.sign(p, x, x + 1, True)
    p = invert(15, mul([3, 1], D.odd), 4)
    l = 1 + R(1, 10**13)
    ratio = 0
    assert l * (
        R(".501")
        + R(".194")
        + R(".1905")
        + R(".1075")
        + R(".0084")
        + R("2.75") * R("6.6") * 41 / 4320
    ) < R("1.174")
    assert R("3.427") + R("1.174") - R("3.09") > R(".051") * 8
    for d in range(310, 4321):
        m = 4320 - d
        defects = m * (R(5 * d - 1422, 4) if d < 1000 else R(29 * m + 7000, 100))
        k = min(m, 5 * d + 1630)
        if k < m:
            assert p[0] * k * k > 5760 * k + R("5.1") * defects
        _, q, s, w, f, z = D.costs[-1]
        tot = (
            s
            + q * d
            + R(".006") * d * d
            + w * m
            + z * defects
            + (R(".375") - f) * m * (m - d) / 540
        )
        tot += R(".53") * d + R("1.174") * m
        tot += l / 4320 * (R(".00062") * k * (1960 * m + defects) + R(".048") * defects)
        tot += R(6 * m * (d - 2160), 4320) + R(".62") * (m * d + R("3.4") * defects) / 4320
        ratio = max(ratio, tot / d)
    assert ratio < R(368, 9) + R(".21")
    print("Maximum cost ratio for 0 to 4010 contacts", ratio)


def test():
    def marks(d):
        n = 4320 - d
        if d > 1600:
            return 1210000 * R(".00031") * n / 4320
        return (R(D.intercept(d), 2160) + R(2501, n) - R(".566")) * R(".00031") * 1210000

    J = [marks(z) for z in range(4321)]
    assert min(b - a for a, b in zip(J, J[1:])) > -R(".09")
    assert all(
        w - R(".91") - 8 * max(0, p - R(".375")) > R(".09") for X, q, s, w, p, z in D.costs + new
    )
    worst = R(0)
    count = 0
    prev = 0
    for X, rho, next_h in limits[:-1]:
        h = prev
        prev = next_h
        for t in range(1, 310):
            n = 4320 - t
            hi = n
            if X < 4:
                hi = min(hi, ((8 + rho) * t) // (8 - rho), ((t - h) * n) // (2160 - 270 * rho))
            u = hi - (hi + t) % 2
            if u < 67:
                continue
            assert t > 1
            d = t + u
            lo = R(8 * u * (u - t), d)
            up = rho * u
            bill = min(
                s
                + q * t
                + R(".006") * t * t
                + w * u
                + z * u * 32
                + (R(".375") - p) * (lo if p > R(".375") else up)
                for y, q, s, w, p, z in D.costs + new
                if y >= X
            )
            loss = (
                bill
                + R(".53") * t
                + R("2.09") * u
                + J[d]
                + (6 * (n * t - 2160 * u) + R(".62") * (n * t + R("3.4") * 32 * u)) / 4320
            )
            assert loss < t * (R(368, 9) + R(".21")), (t, u, X, loss / t)
            count += 1
            worst = max(worst, loss / t)
    print(count, "upper endpoints passed, maximum cost ratio", worst)


if __name__ == "__main__":
    comparisons()
    smaller()
    test()
