"""Exact finite checks for the switch and the absence of affine symmetries.

An element a of V is encoded by a=16*t+x, with q(a)=dot(x,t) mod 2.
The two copies of V give the row and column coordinates of the array.
"""

from collections import Counter

F = range(16)
V = range(256)
pi = (0, 8, 13, 11, 1, 6, 5, 4, 15, 2, 3, 7, 14, 9, 12, 10)


def q(a):
    return ((a >> 4) & a).bit_count() % 2


def span(values):
    S = {0}
    for v in values:
        if v not in S:
            S |= {x ^ v for x in S}
    return frozenset(S)


def linear_images(table=(0,)):
    """Images of the 16 inputs of a linear bijection in binary order."""
    if len(table) == 16:
        yield table
        return
    for b in F:
        if b not in table:
            yield from linear_images(table + tuple(t ^ b for t in table))


def affine(f):
    for x in F:
        b = x & -x
        if f[x] ^ f[0] != f[b] ^ f[x ^ b]:
            return False
    return True


def check_scores():
    counts = Counter((x ^ y, pi[x] ^ pi[y]) for x in F for y in range(x))
    r = [sum(counts[x, y] ** 2 for y in F) for x in F]
    c = [sum(counts[x, y] ** 2 for x in F) for y in F]
    w = [sum(r[a ^ b] * c[pi[a] ^ pi[b]] for b in F) for a in F]
    assert 14 in r and 14 not in c
    assert sum(w.count(t) == 1 for t in w) == 11
    assert r == [0, 12, 12, 14, 12, 16, 12, 10, 16, 20, 10, 12, 16, 16, 14, 12]
    assert c == [0, 16, 16, 10, 10, 16, 12, 16, 20, 16, 12, 10, 10, 12, 12, 16]
    assert w == [
        4 * t
        for t in [700, 702, 696, 705, 710, 709, 700, 709, 700, 686, 713, 684, 699, 716, 711, 704]
    ]
    print("Verified the difference counts and the eleven singleton vertex scores.")


def check_graph():
    assert sorted(pi) == list(F)
    assert len(span(16 * t + pi[t] for t in F)) == 256
    rev = [pi.index(x) for x in F]
    visited = 0
    nontrivial = []
    for lin in linear_images():
        for b in F:
            f = [v ^ b for v in lin]
            visited += 1
            g = [pi[f[rev[y]]] for y in F]
            if affine(g) and f != list(F):
                nontrivial.append((f, g))
            h = [pi[f[pi[x]]] for x in F]
            if affine(h):
                nontrivial.append(("swap", f, h))
    assert visited == 16 * 15 * 14 * 12 * 8 and not nontrivial
    print("Graph spans 8 dimensions. Checked", visited, "affine maps in both orders.")
    print("No nonidentity symmetries or exchanges.")


def change(t):
    assert 0 < t < 16
    A = frozenset(v for v in V if v >> 4 == t and not q(v))
    B = frozenset(v for v in F if (v & t).bit_count() % 2)
    assert len(A) == len(B) == 8 and 0 not in A | B
    return A | B


def check_flat(S):
    x = next(iter(S))
    T = frozenset(x ^ y for y in S)
    assert len(S) == 16 and T == span(T) and not any(map(q, T))
    return T


def check_array(t, initial):
    S = set(initial)
    if t:
        S ^= {(x, y) for x in change(t) for y in change(pi[t])}
    assert (0, 0) in S and len(S) == 4096
    # Shortest squared lengths in each residue are 0, 2, or 4.
    norm = lambda x: 0 if not x else 4 - 2 * q(x)
    diff = S ^ initial
    if t:
        assert len(diff) == 256 and {norm(x) + norm(y) for x, y in diff} == {8}
    rows = [set() for _ in V]
    cols = [set() for _ in V]
    cells = Counter()
    for x, y in S:
        rows[x].add(y)
        cols[y].add(x)
        cells[x >> 4, y >> 4] += 1
    assert {(x, y) for (x, y), n in cells.items() if n > 128} == set(enumerate(pi))
    assert {x for (x, y), n in cells.items() if n == 192} == ({0, t} if t else set())
    for panel in [rows, cols]:
        cnt = Counter(map(check_flat, panel))
        assert cnt.most_common(1) == [(frozenset(F), 240 if t else 256)]
    return S


def check_switches():
    initial = {(x, y) for x in V for y in V if pi[x >> 4] == y >> 4}
    arrays = [check_array(t, initial) for t in F]
    assert len(set(map(frozenset, arrays))) == 16
    # A row lying in both B_t and B_u prevents two simultaneous changes.
    for t in range(1, 16):
        for u in range(1, t):
            assert len(change(t) & change(u)) == 4
    print("Verified 16 arrays, both families of flats and all two-change obstructions.")
    print("In each switch all 256 changed class pairs have minimum squared length 8.")


if __name__ == "__main__":
    check_switches()
    check_scores()
    check_graph()
