"""Angular coefficients and sampling data.  Use --dump only to repeat the search."""

from math import comb, factorial
from six import *
from common import bessel
import sampling
from origin import angular

last = 220
radius_degrees = 22
sampling.Jphys = radius_degrees
pairs = [(i, j) for i in range(len(points)) for j in range(i + 1)]


def angular_data(n=400, m=94):
    ctx.prec = 1180
    a, h = kernel("R")
    _, _, Qp = radialpoly()
    correction = Poly(
        [ball(gamma * r) * v * moment(Qp, i) for i, v in enumerate(bessel(m).coeffs())]
    )
    coeff, err = {}, []
    for i, j in pairs:
        u, v = ball(points[i] + points[j]), 2 * ball(points[i] * points[j]).sqrt()
        A, B0 = a * u, a * v
        h0 = h(Poly([A, -B0]))
        z = (-A).exp()
        ex = [z]
        for k in range(1, n):
            ex.append(ex[-1] * B0 / k)
        assert B0 / (n + 1) < R(".5")
        rem = 2 * sum(abs(x) for x in h0.coeffs()) * abs(ex[-1]) * B0 / n
        t = R.pi() ** 2 * (u + v)
        assert t / ((m + 1) * (m + 8)) < R(".5")
        rem += 2 * ball(gamma * r) * integral(Qp) * t**m * 5040 / factorial(m) / factorial(m + 7)
        poly = h0 * Poly(ex) - correction(Poly([u, -v]) * R.pi() ** 2)
        p = angular(poly)
        err.append(rem + sum(abs(x) for x in p[last + 1 :]))
        coeff[i, j] = p[: last + 1]
    print("first angular entry, central shell", *[float(x) for x in coeff[2, 2][:5]])
    print("max coefficient radius", max(float(x.rad()) for row in coeff.values() for x in row))
    print("l1 tail through degree", last, max(float(x) for x in err), flush=True)
    return coeff, err


def radial_sampling(n=68, report=True):
    ctx.prec = 360
    G = {}
    for d in range(radius_degrees + 1):
        dim = comb(d + 15, 15) - comb(d + 13, 15)
        pol, tail = [], []
        for s in points:
            z = R.pi() * ball(2 * s).sqrt()
            c = [
                5040 * (-1) ** k * z ** (d + 2 * k) / factorial(k) / factorial(k + d + 7)
                for k in range(n + 1)
            ]
            pol.append(Poly(c[:-1]))
            assert z**2 / ((n + 1) * (n + d + 8)) < R(".5")
            tail.append(2 * abs(c[-1]))
        h = volume() * ball(r) * dim * 256 * 8
        M = [h / ((8 + d + k) * (9 + d + k)) for k in range(2 * n - 1)]
        for i, j in pairs:
            val = sum(a * b for a, b in zip(M, (pol[i] * pol[j]).coeffs(), strict=True))
            # The full product error, using |omega| <= 1, needs the unshifted moment.
            e = h / 72 * (tail[i] + tail[j] + tail[i] * tail[j])
            G[d, i, j] = val + R(0, e.upper())
    if report:
        print("radial j=0 lower bound", min(float(G[0, i, i].lower()) for i in range(len(points))))
        print(
            "radial sum",
            *[
                float(sum(G[d, i, i] for d in range(radius_degrees + 1)))
                for i in range(len(points))
            ],
        )
    return G


def project(G, j):
    L = {}
    for a, h in enumerate(sampling.products(j)):
        for d, p in h.items():
            if not p or d > last:
                continue
            if d not in L:
                L[d] = {ij: R(0) for ij in pairs}
            for i, k in pairs:
                L[d][i, k] += ball(p) * G[a, i, k]
    return L


def dump(path):
    import numpy as np

    P, err = angular_data()
    G = radial_sampling()
    a = len(points)
    p = np.zeros((last + 1, a, a))
    s = np.zeros((last + 1, last + 1, a, a))
    for i, j in pairs:
        p[:, i, j] = p[:, j, i] = list(map(float, P[i, j]))
    for j in range(last + 1):
        for d, M in project(G, j).items():
            for i, k in pairs:
                s[j, d, i, k] = s[j, d, k, i] = float(M[i, k])
    np.savez(path, P=p, S=s, w=list(map(float, selector)))


if __name__ == "__main__":
    assert __debug__
    if sys.argv[1:2] == ["--dump"]:
        dump(sys.argv[2])
    else:
        angular_data()
        radial_sampling()
