"""Chebyshev nodes for the plane waves and angular expansion on their grid."""

from pathlib import Path
import sys
from math import factorial
from flint import arb_mat as Mat

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "joint"))
from six import *
from common import bessel
from origin import mul_t
import series

N = 52
last = 220
center, width = Q("1.51"), Q(".14")
pairs = [(i, j) for i in range(N) for j in range(i + 1)]
unit = 10**36


def radii():
    return [ball(center) + ball(width) * (R(2 * i + 1) / (2 * N)).cos_pi() for i in range(N)]


def profile(n=400, m=94):
    a, h = kernel("R")
    _, _, Qp = radialpoly()
    correction = Poly(
        [ball(gamma * r) * v * moment(Qp, i) for i, v in enumerate(bessel(m).coeffs())]
    )
    nodes = radii()

    def entry(i, j):
        u, v = nodes[i] ** 2 + nodes[j] ** 2, 2 * nodes[i] * nodes[j]
        A, b = a * u, a * v
        h0 = h(Poly([A, -b]))
        ex = [(-A).exp()]
        for k in range(1, n):
            ex.append(ex[-1] * b / k)
        assert b / (n + 1) < R(".5")
        rem = 2 * sum(abs(x) for x in h0.coeffs()) * abs(ex[-1]) * b / n
        t = R.pi() ** 2 * (u + v)
        assert t / ((m + 1) * (m + 8)) < R(".5")
        rem += 2 * ball(gamma * r) * integral(Qp) * t**m * 5040 / factorial(m) / factorial(m + 7)
        poly = h0 * Poly(ex) - correction(Poly([u, -v]) * R.pi() ** 2)
        return poly.coeffs(), rem

    return entry


def powers(n):
    v = [R(1)]
    data = [[], []]
    for k in range(n):
        data[k % 2].append((v + [R(0)] * (last + 1))[k % 2 : last + 1 : 2] + [sum(v[last + 1 :])])
        v = mul_t(v)
    return list(map(Mat, data))


def project(table, rows, n):
    A, B = [Mat([x[j:n:2] for x in rows]) * t for j, t in enumerate(table)]
    for i, x in enumerate(rows):
        extra = sum(abs(a) for a in x[n:])
        for j, t in enumerate(table):
            c = t.ncols() - 1
            extra += sum(abs(a) * t[k, c] for k, a in enumerate(x[j:n:2]) if 2 * k + j > last)
        yield [(A, B)[d % 2][i, d // 2] for d in range(last + 1)], extra


def calculate(which, n=390):
    ctx.prec = 950
    run = profile()
    rows, err = zip(*(run(i, j) for i, j in which))
    ctx.prec = 500
    table = powers(n)
    out = {}
    for ij, (p, ex), rem in zip(which, project(table, rows, n), err, strict=True):
        assert ex + rem < R("1e-18"), (ij, float(ex), float(rem))
        assert all(x.rad() < R("1e-45") for x in p)
        out[ij] = [int((x * unit).mid().floor().unique_fmpz()) for x in p]
    return out


def grid(workers):
    if workers == 1:
        return calculate(pairs)
    import multiprocessing as mp

    assert 1 < workers <= 18
    with mp.Pool(workers) as pool:
        g = {}
        for part in pool.imap(calculate, [pairs[k : k + 64] for k in range(0, len(pairs), 64)]):
            g.update(part)
    assert len(g) == len(pairs)
    return g


if __name__ == "__main__":
    assert __debug__
    g = grid(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    print("checked pairs", len(g))
    print("PASS")
