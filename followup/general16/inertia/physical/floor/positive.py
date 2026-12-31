"""Positive Fourier pair of higher density followed by independent thinning."""

from fractions import Fraction as Q
from pathlib import Path
import sys

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder.parents[1] / "thick" / "pair"))
import check, counts
from check import arb as R, ctx, ball

rho = Q(".094878")
source = folder / "source.txt"
max_norm = 100000000
max_mass = 6 * 10**12


def read(path=source):
    stream = iter(path.read_text().split())
    density = Q(next(stream))

    def row():
        return [
            (Q(int(next(stream)), 760000000), Q(int(next(stream)), 10**50))
            for _ in range(int(next(stream)))
        ]

    A, B = row(), row()
    assert not list(stream)
    assert rho < density < Q(".096")
    assert A == sorted(A) and A[0][0] == 1
    assert all(0 < x <= check.Z and w > 0 for x, w in A + B)
    assert sum(w for x, w in A) < 10**10
    assert sum(w for x, w in B) < max_mass
    print(
        "density before",
        float(density),
        "retained",
        float(rho / density),
        "added",
        float(1 - rho / density),
    )
    print("physical and spectral shells", len(A), len(B))
    return A, B, density


def test(path=source, full=True):
    A, B, density = read(path)
    options = dict(rho=density, max_norm=max_norm, mass=max_mass)
    U, V = check.finite(A, B, **options)
    ctx.prec = 1024
    q = list(counts.coefficients(B, V, **options))
    scale = ball(rho / density)
    contact = sum(w for x, w in A if x == 1) * rho / density
    print("contact", float(contact))
    weights = []
    linear = []
    for h in (Q(1, 8), Q(3, 20), Q(1, 5)):
        vals = [counts.count(A, q, h, p) * scale for p in (1, 2, 3)]
        val = (90 * vals[0] - 26 * vals[1] - vals[2]) / 63
        assert vals[0] < val
        print("width", h, "linear", vals[0].str(10), "cubic", val.str(10))
        weights.append(val)
        linear.append(vals[0])
    for h in (Q("1.8"), Q(2)):
        val = counts.count(A, q, h, 4) * scale
        print("width", h, "fourth", val.str(10), flush=True)
        weights.append(val)
    assert ball(rho) * R.pi() ** 8 / 40320 > R(".022327639050894")
    if full:
        assert Q("6997.85") < contact < Q("6997.86")
        assert R(".02232769954") < ball(rho) * R.pi() ** 8 / 40320 < R(".02232769955")
        assert Q(".000715") < 1 - rho / density < Q(".000716")
        assert len(A) == 20 and len(B) == 142
        assert [x * Q("9.5") for x, u in B[:3]] == list(map(Q, ["2.239", "2.2395", "3.67"]))
        assert sum(u for x, u in B[:2]) * rho / density < 753
        bounds = [
            "7038.91",
            "7042.73",
            "7052.68",
            "7039.84",
            "7044.76",
            "7057.07",
            "7099.26",
            "7149.25",
        ]
        assert all(t < R(x) for t, x in zip(linear + weights, bounds, strict=True))
        check.exterior(A, U, False, upper=4, denominator=100000, **options)
        check.exterior(B, V, True, denominator=100000, **options)
    return A, B, density


if __name__ == "__main__":
    assert __debug__
    test()
    print("PASS")
