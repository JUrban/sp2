"""Vertex check of the three ordered-coordinate polytopes. Integers only."""

from itertools import combinations as choose
from fractions import Fraction


COMMON = (4, 6, 8, 9)
CASES = (
    (COMMON, (1, 2, 5, 16), (1, 2, 7, 14), (1, 2, 8, 13)),
    (COMMON, (1, 4, 5, 16), (1, 2, 7, 16), (1, 2, 11, 12), (1, 5, 6, 15)),
    (COMMON, (1, 2, 10, 15), (1, 3, 5, 16), (1, 3, 7, 14), (1, 3, 8, 13)),
)


def det(u):
    if not u:
        return 1
    if len(u) == 1:
        return u[0][0]
    if len(u) == 2:
        return u[0][0] * u[1][1] - u[1][0] * u[0][1]
    return sum(
        (-1) ** i * a * det([v[:i] + v[i + 1 :] for v in u[1:]]) for i, a in enumerate(u[0]) if a
    )


def vertices(rows):
    # y_j is z_j-z_{j+1}, j=1,...,16. The indicated subset
    # of nonzero entries and the same number of independent
    # tight rows determine the vertex uniquely.
    col = range(16)
    M = [[sum(t <= j + 1 for t in r) for j in col] for r in rows]
    assert all(M[1][j] >= 1 for j in col)
    zero = (Fraction(0),) * 16
    out = {zero}
    attempts = 0
    for q in range(1, len(M) + 1):
        for js in choose(col, q):
            A = [[r[j] for j in js] for r in M]
            for ii in choose(range(len(M)), q):
                attempts += 1
                L = [A[i] for i in ii]
                d = det(L)
                if d == 0:
                    continue
                t = []
                for l in range(q):
                    v = det([r[:l] + [2] + r[l + 1 :] for r in L])
                    if v * d <= 0:
                        break
                    t.append(v if d > 0 else -v)
                if len(t) < q:
                    continue
                d = abs(d)
                if any(sum(x * y for x, y in zip(r, t)) > 2 * d for r in A):
                    continue
                z = tuple(Fraction(sum(v for v, k in zip(t, js) if k >= j), d) for j in col)
                assert all(sum(z[j - 1] for j in r) <= 2 for r in rows)
                out.add(z)
    print("square systems", attempts, "distinct vertices", len(out))
    return out


def check(rows):
    V = vertices(rows)
    extremal = {(2,) + (0,) * 15, (1,) * 4 + (0,) * 12, (Fraction(1, 2),) * 16}
    norm = {v: sum(a * a for a in v) for v in V}
    assert max(norm.values()) == 4
    assert {v for v in V if norm[v] == 4} == extremal
    print("next squared norm", max(q for q in norm.values() if q != 4))
    # Distance constants at the three farthest vertices.
    for e in sorted(extremal, reverse=True):
        slopes = [
            (4 - sum(x * y for x, y in zip(e, v))) ** 2 / sum((x - y) ** 2 for x, y in zip(e, v))
            for v in V
            if v != e
        ]
        print("squared slope", min(slopes))


if __name__ == "__main__":
    assert __debug__
    for i, rows in enumerate(CASES):
        print("case", i + 1)
        check(rows)
