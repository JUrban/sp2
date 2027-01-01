"""Numerical triangle screen on one outer sphere, twice-products as indices."""

from itertools import combinations_with_replacement
import numpy as np
from scipy.optimize import linprog
import cvxpy as cp
import sys


def gegen(d, t, n):
    t = np.asarray(t)
    B = [0 * t + 1, t]
    for j in range(1, n):
        B.append(((2 * j + d - 2) * t * B[-1] - j * B[-2]) / (j + d - 2))
    return np.array(B)


def grid(s, step=1):
    return list(range(-s, s - 3, step))


def pair(d, ip, s=6):
    z = linprog(-np.ones(len(ip)), -gegen(d, np.array(ip) / s, 40)[1:], np.ones(40))
    print("Pair", d, ip, -z.fun + 1, np.round(z.x, 4))


def section(d, ip, a, s=6):
    if abs(a) == s:
        return 1.0
    t = np.array([(b * s - a * a) / (s * s - a * a) for b in ip if b * s >= 2 * a * a - s * s])
    if not len(t):
        return 1.0
    z = linprog(-np.ones(len(t)), -gegen(d - 1, t, 48)[1:], np.ones(48))
    return -z.fun + 1 if z.success else 1.0e8


def det(a, b, c, s=6):
    return s**3 + 2 * a * b * c - s * (a * a + b * b + c * c)


def solve(d, ip, s=6, degree=18, cuts=True, dump=None, solver="CLARABEL"):
    pair(d, ip, s)
    allip = ip + [s]
    n = len(allip)
    triples = [
        t
        for t in combinations_with_replacement(allip, 3)
        if det(*t, s) >= 0 and (t[-1] != s or t[0] == t[1])
    ]
    rev = {t: i for i, t in enumerate(triples)}
    print("Triples", len(triples))
    t = cp.Variable(len(triples), nonneg=True)

    def T(a, b, c):
        ijk = tuple(sorted((a, b, c)))
        return 0 if ijk not in rev else t[rev[ijk]]

    A = cp.hstack([T(s, a, a) for a in allip])
    nscale = np.sqrt([max(1, section(d, ip, a, s)) for a in ip] + [1])
    print("local bounds", np.round(nscale**2, 4))
    con = [A[-1] == 1, gegen(d, np.array(allip) / s, 36)[1:] @ A >= 0]
    # Project all points of a layer to the sphere orthogonal to the center.
    for j in range(degree + 1):
        tabs = allip if j == 0 else [a for a in ip if a > -s]
        Z = np.zeros((len(tabs) ** 2, len(triples)))
        for i, a in enumerate(tabs):
            for h, b in enumerate(tabs):
                for c in allip:
                    u = tuple(sorted((a, b, c)))
                    if u not in rev:
                        continue
                    p = (
                        1
                        if j == 0
                        else gegen(
                            d - 1,
                            np.clip(
                                (c * s - a * b) / np.sqrt((s * s - a * a) * (s * s - b * b)),
                                -1.0,
                                1.0,
                            ),
                            j,
                        )[j]
                    )
                    Z[i + h * len(tabs), rev[u]] += p
        scale = 1 / nscale if j == 0 else 1 / np.sqrt(nscale[[allip.index(a) for a in tabs]])
        D = np.diag(scale)
        con.append(D @ cp.reshape(Z @ t, (len(tabs), len(tabs)), order="F") @ D >> 0)
    if cuts:
        for i, a in enumerate(ip):
            cap = int(min(1e6, nscale[i] ** 2 + 1.0e-6))
            con.append(sum(T(a, a, b) for b in allip) <= cap * A[i])
            for j, b in enumerate(ip):
                if i == j:
                    continue
                con.append(
                    sum(T(a, b, c) for c in allip) <= int(min(1e6, nscale[j] ** 2 + 1.0e-6)) * A[i]
                )
    prob = cp.Problem(cp.Maximize(cp.sum(A)), con)
    print("Triangle", prob.solve(solver=solver), prob.status)
    if A.value is not None:
        print("A", np.round(A.value, 4))
        if dump:
            with open(dump, "w") as f:
                for a, b in zip(triples, t.value):
                    print(*a, b, file=f)
    return A.value


if __name__ == "__main__":
    d = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    solve(d, grid(6), dump=sys.argv[2] if len(sys.argv) > 2 else None)
