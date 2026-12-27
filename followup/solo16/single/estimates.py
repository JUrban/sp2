"""Exact projection, character and error-budget checks for the short proof."""

import sys, json
from pathlib import Path
from math import comb, factorial as fac

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "rounding"))
from projection import Q, LO, HI, H, Poly, X, data, expand, al
from partner_check import require, interval, radial, ray
from flint import fmpq_mat as Matrix


def shift():
    doc = json.loads((here / "far.json").read_text())
    z = doc["z"]
    scale = doc["scale"]
    require(scale == 10**5 and len(z) == 20 and all(type(i) is int for i in z))
    p, q = radial(z)
    require(q(0) > 0)
    y = (HI / 2) ** 8 * q(0) / Q(159, 5) - p(0)
    require(y < 1610 * scale)
    print("Far character bound", int(y * 1000 / scale) + 1, "/ 1000")
    E = Poly([Q(8**j, fac(j)) for j in range(110)])
    E += Q(10**110, fac(110)) / (1 - Q(10, 111))
    print(
        "Shift ramp and rays",
        interval(p - Q(scale, 2) * (1 - (X - 1) / H) * E, 1, 1 + H),
        ray(p(1 + H + X)),
        ray(-q(LO**2 / 20 + X)),
    )


def projections():
    # A(t) and the cosine minorants.
    A = 3 * X * (1 - Q(4, 5) * X) * (1 - X / 4)
    h, *v = expand(A)
    require(h(1) == Q(13, 40))
    require(sum(t(1) ** 2 / a for t, a in zip(v, al)) < 50**2)
    require(3 * Q(5, 16) < 1)
    T = [
        (Q(1, 16), Q(1, 8), data("0 19.73 -65")),
        (Q(1, 8), Q(3, 8), data("-0.001 11.28 -21.2 7.39")),
        (Q(3, 8), Q(4, 5), data("-0.001 7.21 -11.43 2.89")),
    ]
    require(32 * HI**2 * H / 4 < 15 and 4 * HI**2 * Q(4, 5) < 36)
    require(2 * LO**2 > T[0][2][1] and 2 * HI**4 / 3 < -T[0][2][2])
    c = Poly([Q((-1) ** j, fac(2 * j)) * (2 * LO) ** (2 * j) for j in range(25)])
    for lo, hi, p in T:
        if p[0]:
            print("Minorant cells", interval(1 - c - 4 * (HI - LO) - p, 0, 4 * hi))
        h = [u(lo + (hi - lo) * X) for u in expand(p)]
        for j in range(4):
            a, *v = [sum(u[i] * comb(j, i) / comb(3, i) for i in range(j + 1)) for u in h]
            require(a >= Q(13, 50))
            cap = min(Q(110), 25 + 85 * (a - Q(13, 50)) / Q(19, 100))
            require(sum(w * w / t for w, t in zip(v, al)) <= cap**2)
            print("Control", lo, hi, j, "constant", a, "norm at most", cap)


def budgets():
    # Vector order n,z,R,1. Eliminate n,z by two Schur complements.
    require(3 * (2360 - 1870) ** 2 > 700000 and 20 * 18000 > 350000)
    require(1870 - 1610 - 5 * 20 > 0 and 2 * (1870 - 1610) > Q(13, 50) * 1870)
    base = Matrix(
        [
            [Q(3, 2), 0, 0, -3540],
            [0, 6000, 0, 0],
            [0, 0, 0, 9000],
            [-3540, 0, 9000, 8354400 - 350000],
        ]
    )
    for i, F in enumerate([[Q(13, 50), -25, -6, 0], [Q(9, 20), -110, -6, 0]]):
        for j, G in enumerate([[1, 0, -5, -1610], [Q(13, 40), -50, -8, 0]]):
            b = Matrix([F]).transpose() * Matrix([G])
            b = base + (b + b.transpose()) / 2
            for n in [4, 3]:
                require(b[0, 0] > 0)
                b = Matrix(
                    [
                        [b[r, s] - b[r, 0] * b[0, s] / b[0, 0] for s in range(1, n)]
                        for r in range(1, n)
                    ]
                )
            c = [b[1, 1], 2 * b[0, 1], b[0, 0]]
            require(min(c) > 0)
            print("Product", i + 1, j + 1, "floors", *(int(v) for v in c))


def roots():
    from even_check import polynomials, evaluate, positive_ray

    z = json.loads((here / "roots.json").read_text())
    require(len(z) == 26 and all(type(v) is int for v in z))
    p, q = polynomials(z)
    require(min(p[0], q[0], evaluate(p, 6)) > 0)
    print("Root test frequency cells and depth", positive_ray(q))
    require(all(evaluate(p, 6 * i) < 0 for i in range(2, 100)))
    require(
        all(
            sum(c * comb(j, i) * 600 ** (j - i) for j, c in enumerate(p) if j >= i) < 0
            for i in range(len(p))
        )
    )
    require(sum(Q(3**i, fac(i)) for i in range(15)) > 20)
    require((2 * LO / 3) ** 8 * q[0] > 8 * (p[0] + Q(3, 2) * evaluate(p, 6)))
    require(Q(398, 25) ** 2 > 253)
    print("Covolume eight requires more than thirty roots")


def main():
    roots()
    shift()
    projections()
    budgets()
    print("Projection and budget tests PASS")


if __name__ == "__main__":
    main()
