"""Screen two-frame tests. Exploratory LP, no rigorous bound or example."""

from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, permutations
from math import factorial, prod
import numpy as np
from scipy.optimize import linprog

# Generate representatives with the previously used numerical frame test.
from frames import enum

V = (-3, -2, -1, 0, 0.5, 1, 2, 4)


def profiles():
    for t in V:
        for v in combinations_with_replacement(V, 8):
            if sum(v) != -6 * t or sum((s + t) ** 2 for s in v) > 8:
                continue
            if (t == 4) != (v == (-3,) * 8):
                continue
            if t == -3:
                if v != (2,) * 7 + (4,):
                    continue
            elif 4 in v:
                continue
            yield t, v, tuple(t + s for s in v)


def matrices():
    yield 4 * np.eye(7, dtype=int)
    for k in range(2, 8):
        for small in enum(False, k):
            z = 4 * np.eye(7, dtype=int)
            z[:k, :k] = small
            yield z
            if not np.all(z == z.T):
                yield z.T


def contexts(c):
    for i, (t, v, _) in enumerate(c):
        for u in sorted(set(v)):
            a = list(v)
            a.remove(u)
            yield (t, u, i, v.count(u), tuple(s + t for s in a))


def pairs(rows):
    for t, u, i, _, d in rows:
        for v, w, j, _, e in rows:
            if i <= j and t == w and v == u:
                yield i, j, d, tuple(-x for x in e), 8 - (t + u) ** 2


@lru_cache(None)
def perms(d):
    return np.array(sorted(set(permutations(d))))


def compatible(M, d, e, s):
    D, E = perms(d), perms(e)
    a = ((D @ M[:7, :7]) * D).sum(axis=1)
    b = ((E @ M[7:, 7:]) * E).sum(axis=1)
    c = D @ (M[:7, 7:] * 2) @ E.T
    return (a[:, None] + b[None, :] + c <= s + 1.0e-6).any()


def screen(candidates):
    todo = list(candidates)
    for G in matrices():
        val, U = np.linalg.eigh(np.block([[np.eye(7), G / 4], [G.T / 4, np.eye(7)]]))
        assert min(val) > -1.0e-8
        M = np.ascontiguousarray((U / np.where(val > 1.0e-9, val, 1.0e-6)) @ U.T)
        todo = [p for p in todo if not compatible(M, *p[2:])]
    print("Probe pairs", len(candidates), "eliminated", len(todo))
    return [p for p in candidates if p not in todo]


def size(v):
    return factorial(len(v)) // prod(map(factorial, Counter(v).values()))


def capacity(r, dimension):
    if r < 1:
        return 1
    if r < 2:
        return min(dimension + 1, int(2 / (2 - r)))
    if r == 2:
        return 2 * dimension
    return 3**8  # radius-three volume bound


def opposite(c):
    # The first two axes of the two frames have cross products one,
    # the last six agree. The two orthogonal frames together span 9D.
    m = len(c)
    cap = np.zeros(m)
    move = np.zeros((m, m))
    words = {d: i for i, (_, _, d) in enumerate(c)}
    for i, (t, v, d) in enumerate(c):

        def allowed(q):
            a = 18 - 4 * t + 2 * q
            return a >= 4 and a % 4 != 1 and (t != 2 or -1 - q in V)

        # Permute the two special coordinates. Permutations of
        # the remaining six preserve all conditions.
        r = 4 - sum(x * x for x in d) / 2
        for a, b in sorted(set(permutations(d, 2))):
            tail = list(d)
            tail.remove(a)
            tail.remove(b)
            if not all(map(allowed, tail)):
                continue
            u = size(tail)
            total = 0
            for j in range(-5, 6):
                q1 = j / 2
                q2 = a + b - q1
                if not allowed(q1) or not allowed(q2):
                    continue
                h = r - ((q1 - q2) / 2) ** 2
                if h < 0:
                    continue
                val = capacity(h, 7)
                total += val
                if t == 2:
                    word = tuple(sorted(1 - x for x in [q1, q2] + tail))
                    move[i, words[word]] += u * val
            cap[i] += u * min(total, capacity(r, 8))
    return cap, move


def zonal(t, k):
    a, b = np.ones_like(t), t
    for j in range(1, k):
        a, b = b, ((2 * j + 14) * t * b - j * a) / (14 + j)
    return b


def solve(c, rows, choices, cross):
    m = len(c)
    T = np.array([t for t, _, _ in c])
    axes = np.nonzero(T == 2)[0]
    h = len(axes)
    n = m + len(choices) + h * h
    edges = n - h * h
    A = np.zeros((32, n))
    for k in range(1, 33):
        A[k - 1, :m] = -zonal(T / 4, k)
    E = []
    rhs = []
    for t, u, i, a, _ in rows:
        eq = np.zeros(n)
        eq[i] = a
        for p, (j, k, *_) in enumerate(choices):
            if (i == j and T[k] == u) or (i == k and T[j] == u):
                eq[m + p] = -1
        E.append(eq)
        rhs.append(0)
    for t, a in [(4, 1), (-3, 8)]:
        row = np.zeros(n)
        row[:m] = T == t
        E.append(row)
        rhs.append(a)
    bounds = [(0, None)] * n
    if cross:
        cap, move = opposite(c)
        bounds[:m] = [(0, a) for a in cap]
        for j, i in enumerate(axes):
            eq = np.zeros(n)
            eq[i] = 1
            eq[edges + j * h : edges + (j + 1) * h] = -1
            E.append(eq)
            rhs.append(0)
            for k, g in enumerate(axes):
                bounds[edges + j * h + k] = (0, move[i, g])
                if j < k:
                    eq = np.zeros(n)
                    eq[edges + j * h + k] = 1
                    eq[edges + k * h + j] = -1
                    E.append(eq)
                    rhs.append(0)
    obj = np.zeros(n)
    obj[:m] = -1
    r = linprog(obj, A, np.zeros(len(A)), E, rhs, bounds=bounds)
    assert r.success
    print(len(choices), "probe pairs, across-contact test", cross, "size %.8f" % (-r.fun))
    print("counts", " ".join("%.5f" % r.x[:m][T == v].sum() for v in V))


if __name__ == "__main__":
    c = list(profiles())
    rows = list(contexts(c))
    cand = list(pairs(rows))
    print(len(c), "profiles")
    solve(c, rows, cand, False)
    good = screen(cand)
    solve(c, rows, good, False)
    solve(c, rows, good, True)
