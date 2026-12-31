"""Optional numerical discovery of a certificate. No role in the proof."""

import numpy as np
from itertools import combinations_with_replacement
from pathlib import Path
import cvxpy as cp
import scipy.sparse as sp

G = Path(__file__).resolve().parents[4]


def data():
    f = (G / "uniqueness/cyclic/data.txt").read_text().splitlines()
    return (np.array(f[1].split(), float) / 25) ** 2, np.array(f[2].split(), float) * 1.0e-6, 10.24


def make(r, m, T, J=30, grid=24):
    L = len(m)
    H = (L + 1) * L // 2
    rows = list(combinations_with_replacement(range(L), 2))
    tab = {k: i for i, k in enumerate(rows)}
    Il, Ir = np.array(rows).T
    v, u = r[Il], r[Ir]
    fac = np.sqrt(m[Il] * m[Ir])
    rel = np.array([[tab[min(i, j), max(i, j)] for j in range(L)] for i in range(L)]).ravel()
    triples = [
        (i, j, k)
        for i, j, k in combinations_with_replacement(range(L), 3)
        if r[k] <= (r[i] ** 0.5 + r[j] ** 0.5) ** 2 + 1e-7
    ]
    M = len(triples)
    entries = []
    for num, (i, j, k) in enumerate(triples):
        for a, b, c in set([(i, j, k), (i, k, j), (j, k, i)]):
            entries.append((num, tab[a, b], r[c], m[i] * m[j] / m[a] / m[b]))
    for it, (i, j) in enumerate(rows):
        for val in np.linspace(
            T, (r[i] ** 0.5 + r[j] ** 0.5) ** 2 - 0.2 * 2 * np.sqrt(r[i] * r[j]), grid
        ):
            entries.append((M, it, val, 1.0))
            M += 1
    entry, row, dist, f = np.array(entries).T
    entry = entry.astype(int)
    row = row.astype(int)
    t = ((u[row] + v[row] - dist) / (2 * (u[row] * v[row]) ** 0.5)).clip(-1, 1)
    Z = [np.ones(len(t)), t]
    for k in range(1, J):
        Z.append(((2 * k + 14) * t * Z[-1] - k * Z[-2]) / (k + 14))
    F = [sp.csr_matrix((f * z, (row, entry)), shape=(H, M)) for z in Z]
    a = cp.Variable(M, nonneg=True)
    z = cp.Variable()
    constraints = [F[0] @ a == 1 - (Il == Ir) / m[Il]]
    for k in range(1, J + 1):
        P = cp.reshape(cp.multiply(fac, F[k] @ a)[rel], (L, L), order="C")
        constraints.append(P + cp.diag(cp.promote(1 - z, (L,))) >> 0)
    problem = cp.Problem(cp.Maximize(z), constraints)
    val = problem.solve(solver="CLARABEL", max_iter=160)
    print("largest margin", val, problem.status)
    c = a.value
    print("residual", max(abs(F[0] @ c - 1 + (Il == Ir) / m[Il])))
    print(
        "minima",
        np.array(
            [np.linalg.eigvalsh((fac * (b @ c))[rel].reshape(L, L))[0] + 1 for b in F[1:]]
        ).round(7),
    )
    print("angles", t.min(), t.max(), len(c))
    return c


if __name__ == "__main__":
    r, m, T = data()
    v = make(r, m * 1.25, T)
    w = np.rint(v * 10**13).astype(np.int64)
    dest = Path("candidate.txt")
    with dest.open("w") as f:
        for row in w[:84].reshape(7, 12):
            print(*row, file=f)
        for row in w[84:].reshape(28, 24):
            print(*row, file=f)
    print(
        "matches committed coefficients:",
        dest.read_bytes() == Path(__file__).with_name("coefficients.txt").read_bytes(),
    )
