"""Horizontal distance tests on small quotients of the scaled E8."""

import numpy as np
from itertools import product


def shells(n=2):
    g = 2 * np.eye(8, dtype="i")
    for i, j in [(0, 1), (0, 2), (2, 3), (0, 4), (4, 5), (5, 6), (6, 7)]:
        g[i, j] = g[j, i] = -1
    e = np.eye(8, dtype="i")
    V = []
    for q, start in enumerate([e[0] * 0, e[0], e[1] + e[2], e[1] + e[2] + e[4]][: n + 1]):
        work = [start]
        seen = {tuple(start)}
        for x in work:
            for i, t in enumerate(g @ x):
                if t:
                    y = x.copy()
                    y[i] -= t
                    if tuple(y) not in seen:
                        seen.add(tuple(y))
                        work.append(y)
        V.append(np.array(work))
    return g, V


def reps(g, k):
    # Orbits under reflections on a functional.
    seen = set()
    for a in product(range(k), repeat=8):
        if a in seen:
            continue
        work = [np.array(a, dtype="i")]
        seen.add(a)
        for x in work:
            for i, v in enumerate(x):
                if v:
                    y = tuple((x - v * g[i]) % k)
                    if y not in seen:
                        seen.add(y)
                        work.append(np.array(y, dtype="i"))
        if np.gcd.reduce([*a, k]) == 1:
            yield np.array(a), len(work)


def graph(V, a, k):
    bits = np.arange(256)[:, None] >> np.arange(8) & 1
    fn = bits @ a
    val = np.full(256 * k, 4, dtype=np.int8)
    for i in reversed(range(len(V))):
        x = V[i]
        val[((x % 2) @ (1 << np.arange(8))) + 256 * ((x // 2 @ a) % k)] = i

    def rows(ids):
        # j-i: carry is minus the mass of coordinates i=1,j=0
        j = np.arange(256 * k)
        ii = ids[:, None]
        return val[((ii ^ j) % 256) + 256 * ((j // 256 - ii // 256 - fn[(ii & ~j) % 256]) % k)]

    return val, rows


def clique(A, t):
    if t < 1:
        return []
    if len(A) < t:
        return None
    d = A.sum(axis=1)
    if t == 1:
        return [0]
    ids = np.argsort(-d)
    if d[ids[t - 1]] < t - 1:
        return None
    for j, u in enumerate(ids[: len(ids) - t + 1]):
        if d[u] < t - 1:
            break
        row = ids[j + 1 :]
        t2 = row[A[u, row]]
        if len(t2) < t - 1:
            continue
        z = clique(A[np.ix_(t2, t2)], t - 1)
        if z is not None:
            return [u] + t2[z].tolist()
    return None


def run(k):
    g, V = shells(3)
    for a, count in reps(g, k):
        val, rows = graph(V, a, k)
        near = np.where(val >= 3)[0]
        t = clique(rows(near)[:, near] >= 3, k)
        print(
            k,
            "".join(map(str, a)),
            count,
            np.bincount(val),
            "excess",
            near[t].tolist() if t else None,
            flush=True,
        )


if __name__ == "__main__":
    import sys

    for k in map(int, sys.argv[1:]):
        run(k)
