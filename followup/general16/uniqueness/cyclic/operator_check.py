"""Verified seven-radius operators at degrees 0-47. Needs python-flint and NumPy.

NumPy only suggests integers and holds tables. Each nonzero block entry is
individually enclosed by Arb before storage, and the final positivity tests
are integer computations. No stored matrix data or external solver required.
"""

import argparse
import sys
from math import comb
from multiprocessing import Pool

import numpy as np
from flint import arb, ctx, fmpz_mat

from certificate import R, parameters

SCALE = 10**9
L = 48
T = 7
N = 320
M = 200
W = T + N
HEIGHT = W + M


def ball(q):
    return arb(q.numerator) / q.denominator


def nodes(lo, hi, n):
    half = (hi - lo) / 2
    for j in range(n):
        point, weight = arb.legendre_p_root(n, j, weight=True)
        yield (lo + hi) / 2 + half * point, half * weight


def add_zonal(values, first, x, b, lam):
    # Accumulate b * Z_{j-first}^{(2+2*lam)}(x) in values[j].
    a = b
    b = b * x
    values[first] += a
    values[first + 1] += b
    for j in range(1, L - first - 1):
        a, b = b, ((2 * j + 2 * lam) * x * b - j * a) / (j + 2 * lam)
        values[first + j + 1] += b


def initialize():
    global radii, lengths, atoms, correction, area, constant, cutoff
    ctx.prec = 180
    d, r, m, w = parameters()
    area = ball(d)
    cutoff = ball(R)
    constant = arb(2**14) / comb(14, 7) / arb.pi()
    points = [(ball(a), ball(b / (d * a**15))) for a, b in zip(r, m)]
    points += list(nodes(cutoff, arb(9), N))
    points += list(nodes(arb(9), arb(9) + cutoff, M))
    radii, lengths = zip(*points)
    atoms = [(ball(a * a), ball(b / (a**14))) for a, b in zip(r, m)]
    correction = {triple: ball(1 + c) for triple, c in w.items()}


def entry(i, j):
    x, y = radii[i], radii[j]
    if abs(x - y) >= cutoff:
        return [0] * L
    xy = x * y
    s = x * x + y * y
    cosine = (s - cutoff**2) / (2 * xy)
    assert -1 < cosine < 1
    sine2 = 1 - cosine**2
    sine = sine2.sqrt()
    # Integral of sin(theta)^14 on [0, acos(cosine)].
    cap = cosine.acos()
    term = cosine * sine
    for k in range(2, 15, 2):
        cap = ((k - 1) * cap - term) / k
        term *= sine2
    factor = (xy**7) * xy.sqrt() * constant * (lengths[i] * lengths[j]).sqrt()
    values = [-cap * area * factor] + [arb(0) for _ in range(L - 1)]
    add_zonal(values, 1, cosine, -factor * area * (sine2**7) * sine / 15, 8)
    for k, (a2, m) in enumerate(atoms):
        t = (s - a2) / (2 * xy)
        if t >= 1:
            continue
        assert -1 < t < 1
        e = 1 - t * t
        b = factor * m / xy * (e**6) * e.sqrt()
        if i < T and j < T:
            b *= correction[tuple(sorted((i, j, k)))]
        add_zonal(values, 0, t, b, 7)
    out = []
    for value in values:
        z = value * SCALE
        center = round(float(z))
        assert -(2**62) < center < 2**62 and abs(z - center) < 1
        out.append(center)
    return out


def row(i):
    return i, np.array([entry(i, j) for j in range(min(W, i + 1))], dtype=np.int64)


def blocks(workers):
    result = np.zeros((HEIGHT, W, L), dtype=np.int64)
    with Pool(workers, initializer=initialize) as pool:
        for i, v in pool.imap_unordered(row, range(HEIGHT)):
            result[i, : len(v), :] = v
            if i < W:
                result[:i, i, :] = v[:i, :]
    return result


def positive(g):
    assert g.nrows() == T and g == g.transpose()
    a = g.tolist()
    for k in range(1, T + 1):
        assert fmpz_mat([r[:k] for r in a[:k]]).det() > 0


def schur(table):
    s = SCALE
    eye = fmpz_mat(np.eye(T, dtype=int).tolist())
    H = fmpz_mat(table[:T, :T].tolist()) + eye * s
    c = table[T:, :T]
    a = table[T:, T:].copy()
    a[np.diag_indices(N)] += s
    # Suggest a degree-(N-1) polynomial on [R,9] for each column.
    x = np.linalg.solve(a[:N], c[:N])
    X = fmpz_mat(np.rint(s * x).astype(np.int64).tolist())
    C = fmpz_mat(c.tolist())
    A = fmpz_mat(a.tolist())
    Xt = X.transpose()
    positive(eye * s**2 - Xt * X)
    Y = A * X
    D = C * s - Y
    residual = D.transpose() * D
    positive(eye * (9 * s**4) - residual * 2500)
    # Pad the trial function by zero on the last M nodes.
    padded = fmpz_mat(X.tolist() + [[0] * T for _ in range(M)])
    U = padded.transpose() * C
    J = padded.transpose() * Y
    # Scale the Schur expression by 3*s**4, using gamma=3/20.
    F = H * (3 * s**3) - (U + U.transpose()) * (3 * s**2) + J * (3 * s) - residual * 20
    positive(F * 200 - eye * (3 * s**4))


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    values = blocks(args.workers)
    print("All entries certified to within 1e-9, including weights.", flush=True)
    for ell in range(L):
        schur(values[:, :, ell])
        if ell % 8 == 7:
            print("Passed degrees", ell - 7, "through", ell, flush=True)
    print("PASS. Trial norms below 1, residuals below 3/50 and Schur margins above 1/200.")
