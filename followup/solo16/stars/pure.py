"""Vary the two pure parts while keeping all 3840 mixed contacts fixed.

All spaces are F_2-spaces. No enumeration of packings outside this family
is used. The proof of completeness is in stars.tex.
"""

from collections import Counter
from switch import F, V, q, pi, span, check_flat, change

zero = frozenset(F)
nonzero = range(1, 16)
H = {i: frozenset(v for v in V if v >> 4 == i and q(v)) for i in nonzero}
D = {i: frozenset(v for v in V if v >> 4 == i and not q(v)) for i in nonzero}
B = {i: change(i) - D[i] for i in nonzero}


def singular_four_spaces():
    spaces = {frozenset({0})}
    for size in [2, 4, 8, 16]:
        bigger = set()
        for S in spaces:
            for v in V:
                if v not in S and all(q(v ^ w) == 0 for w in S):
                    T = S | {v ^ w for w in S}
                    assert len(T) == size
                    bigger.add(T)
        spaces = bigger
    return spaces


def half_test(S):
    """Complete each frame to the affine flat avoiding S.

    The cells with given second label all share this first-index set.
    Exactly the rows outside S must have one frame each.
    """
    touched = Counter()
    for i in nonzero:
        choices = [A for A in [D[i], B[i]] if S.isdisjoint(A)]
        (A,) = choices
        check_flat(A | H[i])
        touched.update(A | H[i])
    return all(touched[x] == int(x not in S) for x in V)


def parts(a):
    P = {i: (D[i] if i != a else B[i]) for i in nonzero}
    Q = {i: change(i) - P[i] for i in nonzero}
    rows = {i: P[i] | H[i] for i in nonzero}
    rows[0] = (zero - B[a]) | D[a] if a else zero
    for A in rows.values():
        check_flat(A)
    assert sum(map(len, rows.values())) == len(frozenset.union(*rows.values())) == 256
    for i in nonzero:
        check_flat(Q[i] | H[i])
    return rows, P, Q


def check_shears():
    for i in [1, 2, 4, 8]:
        for j in [1, 2, 4, 8]:
            if i >= j:
                continue
            t = next(x for x in [1, 2, 4, 8] if x not in (i, j))
            h = t * 17
            vectors = [h, h ^ i, h ^ j, h ^ i ^ j]
            assert all(q(v) for v in vectors)
            for x in V:
                y = x
                for v in vectors:
                    if q(y ^ v) ^ q(y) ^ q(v):
                        y ^= v
                target = x ^ (i if x & (j << 4) else 0) ^ (j if x & (i << 4) else 0)
                assert y == target and q(y) == q(x)
    print("All six elementary shears agree with four root reflections.")


def check():
    check_shears()
    assert sorted(pi) == list(F) and pi[0] == 0
    assert len(span(t * 16 + pi[t] for t in F)) == 256
    assert len(span(x ^ y for A in H.values() for x in A for y in A)) == 16
    spaces = singular_four_spaces()
    assert len(spaces) == 270
    flat_counts = Counter()
    classes = set()
    ok = set()
    for S in spaces:
        W = frozenset(v >> 4 for v in S)
        classes.add(W)
        k = len(W).bit_length() - 1
        flat_counts[k] += 1
        assert half_test(S) == (k <= 1)
        if k <= 1:
            ok.add(S)
    assert len(classes) == 67 and flat_counts == {0: 1, 1: 15, 2: 70, 3: 120, 4: 64}
    panels = {i: parts(i) for i in F}
    assert {p[0][0] for p in panels.values()} == ok
    print("270 pure choices by projection dimension:", sorted(flat_counts.items()))
    print("Projected subspaces:", len(classes), "passing the frame test:", len(ok))
    print(
        "Fixed coordinates. Extendible pairs:",
        len(ok) ** 2,
        "excluded:",
        len(spaces) ** 2 - len(ok) ** 2,
    )
    print(
        "Distinct projected pairs. Extendible:",
        len(ok) ** 2,
        "excluded:",
        len(classes) ** 2 - len(ok) ** 2,
    )

    counts = Counter()
    for a, (L, P, Q) in panels.items():
        for b, (R, T, U) in panels.items():
            # If a changed half meets another prescribed singular index set,
            # all eight opposite entries must be possible in that other set.
            possible = []
            for i in nonzero:
                j = pi[i]
                if all(
                    (U[j].isdisjoint(T[pi[k]]) or P[i] <= Q[k])
                    and (Q[i].isdisjoint(P[k]) or T[j] <= U[pi[k]])
                    for k in nonzero
                    if i != k
                ):
                    possible.append(i)
            assert possible == [i for i in nonzero if a in (0, i) and b in (0, pi[i])]
            if len(possible) > 1:
                assert a == b == 0
                for i in possible:
                    for k in possible:
                        if i != k:
                            assert Q[i] & Q[k] and T[pi[i]].isdisjoint(T[pi[k]])
            base = {(x, y) for i in F for x in L[i] for y in R[pi[i]]}
            assert len(base) == 4096 and (0, 0) in base
            assert {x for x, y in base if y == 0} == L[0]
            assert {y for x, y in base if x == 0} == R[0]
            assert all(y >> 4 == pi[x >> 4] for x, y in base if q(x) and q(y))
            for i in possible:
                j = pi[i]
                assert Q[i] <= L[0] and U[j] <= R[0]
                switched = base ^ {(x, y) for x in change(i) for y in change(j)}
                assert len(switched) == 4096
                rows = [set() for _ in V]
                cols = [set() for _ in V]
                for x, y in switched:
                    rows[x].add(y)
                    cols[y].add(x)
                for S in set(map(frozenset, rows + cols)):
                    check_flat(S)
                assert rows[0] == R[0] and cols[0] == L[0]
            counts[1 + len(possible)] += 1
    assert counts == {1: 210, 2: 45, 16: 1}
    print("Extensions per compatible star:", sorted(counts.items()))
    print("Total arrays:", sum(k * n for k, n in counts.items()))


if __name__ == "__main__":
    check()
