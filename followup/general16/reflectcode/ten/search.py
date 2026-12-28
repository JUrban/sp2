"""Search by nonnegative Bernstein coefficients. Verification is separate."""

from math import comb, factorial, pi
from fractions import Fraction as Q
import numpy as np
from flint import fmpz_mat
import json
from scipy.optimize import linprog


def restrict(m, a, b, N, ray=False):
    # exact numerator in s with endpoints a/N,b/N; for ray use s=a/N+z
    H = []
    for k in range(m + 1):
        f = [comb(k, j) * a ** (k - j) * b**j for j in range(k + 1)]
        if not ray:
            f = np.convolve(
                np.array(f, dtype=object),
                np.array([comb(m - k, l) for l in range(m - k + 1)], dtype=object),
            ).tolist()
        H.append([x * N ** (m - k) for x in f] + [0] * (m + 1 - len(f)))
    return fmpz_mat(H).transpose()


def base(d, alpha, b, l):
    # P(s),Q(s) physical, s=b t, Fourier variable pi^2/b frequency squared.
    # l=L=bound on squared enlargement. h=(2-l)/l
    fac = factorial(d)
    h = (2 - l) / l
    e = [fac // factorial(i) for i in range(d + 1)]
    F = [
        [(-1) ** i * comb(k + alpha, k - i) * e[i] if k >= i else 0 for k in range(d + 1)]
        for i in range(d + 1)
    ]
    S = [(1, 0, False), (1, 0, True)]
    for q in range(2):
        S[q] = fmpz_mat([([0] * (d + 1) + v if q else v + [0] * (d + 1)) for v in F])
    for a, c in [
        (-1, 0),
        (1, 0),
        (1 - Q(4, 5) * (1 + h), Q(4, 5) * h / b),
        (1 - Q(4, 5) * (Q(4, 5) + Q(18, 5) * h), Q(4, 5) * Q(18, 5) * h / b),
    ]:
        w = Q(a).denominator * Q(c).denominator
        S.append(
            fmpz_mat(
                [
                    [(-e[j] * w if i == j else 0) for j in range(d + 1)]
                    + [
                        (
                            -e[j] * int(a * w)
                            if i == j
                            else (-e[j] * int(c * w) if i == j + 1 else 0)
                        )
                        for j in range(d + 1)
                    ]
                    for i in range(d + 1 + (c != 0))
                ]
            )
        )
    return S


def rows(d, b, N, l):
    S = base(d, 2, b, l)
    for j, A in enumerate(S):
        lo, hi = [(0, 5 * d), (0, 5 * d), (0, 4 * d), (b, 4 * d), (0, b), (3 * b // 4, b)][j]
        if j == 5:
            lo = 3 * b // 4
        m = A.nrows() - 1
        for a in range(lo * N, hi * N):
            if a > 30 * N and a % N:
                continue
            if a > 18 * N and a <= 30 * N and a % max(1, N // 2):
                continue
            if a == 30 * N:
                step = N
            elif a > 30 * N:
                step = N
            elif a >= 18 * N:
                step = max(1, N // 2)
            else:
                step = 1
            yield restrict(m, a, a + step, N) * A
        if j < 4:
            yield restrict(m, hi, 1, 1, True) * A


def search(d, b, N, l, sc, eps):
    V = np.vstack([np.asarray(h.tolist(), float) for h in rows(d, b, N, l)])
    scale = np.tile(sc ** np.arange(d + 1), 2)
    W = V * scale
    W /= np.max(np.abs(W), axis=1)[:, None]
    F = [comb(i + 2, i) for i in range(d + 1)]
    c = np.r_[F, np.zeros(d + 1)] * scale
    eq = np.tile(np.eye(d + 1)[0], 2)[None, :]
    rv = linprog(
        -c,
        -W,
        np.full(len(W), -eps),
        eq,
        [1],
        bounds=(None, None),
        options=dict(
            threads=1, primal_feasibility_tolerance=1.0e-10, dual_feasibility_tolerance=1.0e-10
        ),
    )
    if rv.success:
        v = rv.x * scale
        cost = -rv.fun * 256 * (pi * (2 - float(l)) / b) ** 3
        print(d, b, N, float(l), sc, eps, cost, (W @ rv.x).min(), len(V), flush=True)
        return cost, v
    print(d, b, sc, rv.message[:34], flush=True)
    return 0, None


if __name__ == "__main__":
    cost, x = search(15, 10, 4, Q(251, 250), 0.8, 5e-7)
    if x is None:
        raise SystemExit("Linear optimization failed")
    row = np.rint(x * 10**11).astype("int64").tolist()
    with open("candidate.json", "w") as out:
        print(json.dumps(dict(p=row[:16], q=row[16:]), indent=2), file=out)
