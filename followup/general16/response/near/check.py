"""Counts through a variable cutoff using the two independent response verifiers."""

from fractions import Fraction as R
from math import factorial as fac
from pathlib import Path
import json, sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from verify import Q, P, expand, coef, ray, segment, show, F, g, v, q, x, y, u
import audit as a
from numbers_check import factor


def test(path, second=False):
    doc = json.loads(Path(path).read_text())
    N = doc["scale"]
    assert doc["shift"] == 0 and int(doc["den"]) in (1, 20)
    den = doc["den"]
    M = R(doc["M"])
    cut = R(doc["cut"])
    assert M in (276, 280) and 0 < cut < 1
    print("M", M, "squared cutoff", 4 + 2 * cut, "price", R(1, den))
    if not second:
        tau = Q(str(cut))
        A, b, h, eta = coef(doc)
        z = [Q(v, N) for v in doc["z"]]
        t = P([0, 1])
        Y = expand(z)
        J = expand(z, True)
        assert J(0) > 0
        print("rays", ray(J), ray(-Y(24 + t)), flush=True)
        D = (
            g(t) ** 2 * Q(str(M)) * eta * (1 - t) ** 4
            - 2 * (1 - t) * g(t) * sum(a0 * c for a0, c in zip(v(t), b))
            + (1 - t) ** 2 * F(A, t, t, 0 * t)
        )

        def series(t):
            return sum(t**k / fac(k) for k in range(71))

        assert Q(2 * 12**71, fac(71)) < Q(1, 10**18)
        radial = 5000 * g(t) ** 2 * Y(16 + 8 * t) * series(4 - 4 * t) / series(Q(12))
        for sign in (-1, 1):
            L = -D - radial * (1 + sign * Q(1, 10**17))
            print(
                "intervals",
                sign,
                segment(L + g(t) ** 2 / den, Q(0), tau),
                segment(L, tau, Q(1)),
                flush=True,
            )

        def cyc(i, j, k):
            return g(k) * (
                (1 - i) * (1 - j) * F(A, i, j, 4 + 2 * k)
                - eta * g(i) * g(j) * q(i) * q(j) * (1 - k) ** 4
            )

        show(-cyc(x, y, u) - cyc(y, u, x) - cyc(u, x, y), "triangle")
        show(-F(A, x, y, 6 + u * (10 + 4 * (x + y))), "long")
    else:
        a.load(path)
        assert a.m == 9
        Y = a.laguerre(a.z)
        J = a.laguerre([(-1) ** i * c for i, c in enumerate(a.z)])
        assert J[0] > 0
        print("rays", a.tail(J, 0), a.tail([-v for v in Y], 24))
        for n in (74, 75):
            a.show(
                (79 + n,),
                lambda t: a.short(t * cut, Y, n) + a.g(t * cut) ** 2 * R(N, den),
                "inside",
            )
            a.show((79 + n,), lambda t: a.short(cut + (1 - cut) * t, Y, n), "outside")
        a.show((14, 14, 14), a.angular, "short triangle")
        a.show((12, 12, 9), a.long_edge, "long edge")
    js = sum((-1) ** i * c for i, c in enumerate(doc["z"]))
    slope = den * 5000 * factor * js / N
    val = slope - R(den * (5000 * sum(doc["z"]) + doc["top"]), N)
    print("lower bound", val // 1, "slope", slope // 1, "approx", float(val))
    table = {
        (280, 405): (739, 281899, 1549),
        (280, 410): (2576, 137784, 745),
        (280, 420): (3541, 65840, 342),
        (276, 401): (1217, 1694802, 9758),
        (276, 402): (2740, 837526, 4804),
        (276, 410): (3961, 156202, 873),
    }
    start, rise, price = table[M, 400 + 200 * cut]
    assert val > start and slope > rise and den * doc["eta"] * 10000 > N * price
    assert 739 + 4 * R("4280.61") * R(".1549") > 3391


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for path in sys.argv[2:] or sorted(here.glob("*.json")):
        test(path, sys.argv[1] == "audit")
