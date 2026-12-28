"""Generate candidate projected inequalities. Only weight.py is needed to check them."""

import numpy as np
from scipy.optimize import linprog
from weight import check, TOP, SCALE, Q, P, segments, bounds, UNIT, at
from math import floor
import weight

MINIMUM = 0.9802
PENALTIES = (250, 1000, 4000, 16000, 64000)


def fit(who, l, r):
    a = Q(l, SCALE)
    b = Q(r, SCALE)
    N = 4 if who == "B" else 7
    offset = 0
    target = []
    for i in range(N + 1):
        p = [0] * N
        if i:
            p[i - 1] = 1
        target.append(np.array([float(x) for x in bounds(who, a, b, p)]))
    obj = (np.stack(target[1:]) - target[0]).T
    val = target[0] / UNIT
    R = [np.c_[-obj, np.ones(len(val))]]
    D = [val]
    for n, d in [(4, 4)] if who == "B" else [(2, 3), (4, 4)]:
        for lo, hi, terms in segments(n, a, b):
            x = np.linspace(float(lo), float(hi), 501)
            w = np.zeros((len(x), N + 1))
            w[:, offset : offset + d] = x[:, None] ** (2 * np.arange(d))
            y = x * 0
            for c, e in terms:
                y += (
                    np.polynomial.polynomial.polyval(float(c) + float(e) * x, np.array(P, float))
                    * 1.0e-9
                )
            R.append(w)
            D.append(y)
            for u in (float(lo), float(hi)):
                if n == 2:
                    v = 2 - float(b * b)
                    f = sum(
                        np.polynomial.polynomial.polyval(z, np.array(P, float)) * 1e-9
                        for z in [v + 2 * float(a) * u, v - 2 * float(b) * u]
                        if z > float(weight.CUTOFF) + 1e-12
                    )
                else:
                    f = (
                        np.polynomial.polynomial.polyval(
                            float(a) * (2 * u - float(b)), np.array(P, float)
                        )
                        * 1e-9
                        if (
                            2 * u - float(b) > 1e-12
                            if not weight.CUTOFF
                            else float(a) * (2 * u - float(b)) > float(weight.CUTOFF) + 1e-12
                        )
                        else 0.0
                    )
                t = np.zeros((1, N + 1))
                t[0, offset : offset + d] = u ** (2 * np.arange(d))
                R.append(t)
                D.append([f])
        offset += d
    res = linprog(
        -np.eye(N + 1)[-1], A_ub=np.vstack(R), b_ub=np.concatenate(D), bounds=(None, None)
    )
    if not res.success:
        raise RuntimeError(res.message)
    if -res.fun < MINIMUM:
        return
    q = [floor(x * UNIT) for x in res.x[:-1]]
    for penalty in PENALTIES:
        p = q.copy()
        p[0] -= penalty
        if who == "V":
            p[3] -= penalty
        try:
            check(who, a, b, p)
        except AssertionError:
            continue
        return p


def make(who, l, r):
    p = fit(who, l, r)
    if p is not None:
        print(who, l, r, *p, flush=True)
        return
    if r - l <= 2:
        raise ValueError((who, l, r))
    m = (l + r) // 2
    make(who, l, m)
    make(who, m, r)


if __name__ == "__main__":
    for who in ("B", "V"):
        make(who, 0, TOP)
