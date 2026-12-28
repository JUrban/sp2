"""Independent polyhedra in PPL and a direct check of the layer polynomials."""

from fractions import Fraction as F
from collections import Counter
import itertools as it
import ppl
from flint import fmpq as Q, fmpq_poly

x = fmpq_poly([0, 1])


def layer(r, expected):
    # Work in inner products directly. Extract coefficients from the top.
    f = x * (x * x - 1) * (x * x - 4) * (x + 4) ** 2 if r == 4 else x**2 * (x * x - 1) * (x + 3)
    val = f(r)
    P = [fmpq_poly([1]), x / r]
    for i in range(1, f.degree()):
        P.append(((2 * i + 13) * x * P[-1] / r - i * P[-2]) / (i + 13))
    row = []
    for i in reversed(range(f.degree() + 1)):
        z = f[i] / P[i][i]
        assert z > 0
        row.insert(0, z)
        f -= z * P[i]
    assert not f and val / row[0] == expected
    print("Layer", r, *row, flush=True)


# h in increasing order and y=10t.
h = [ppl.Variable(i) for i in range(6)]
y = ppl.Variable(6)


def all_faces(full, start, stop):
    P = ppl.C_Polyhedron(7, "universe")
    for a, b in zip(h, h[1:]):
        P.add_constraint(a <= b)
    P.add_constraint(h[0] >= -3)
    P.add_constraint(h[-1] <= 3)
    P.add_constraint(10 * y >= start)
    P.add_constraint(10 * y <= stop)
    forms = []
    for m in (6, 0, 4, 2) if full else (0, 5, 2):
        for S in it.combinations(range(6), m):
            forms.append(sum((-10 if j in S else 10) * a for j, a in enumerate(h)) - y)

    def split(C, i):
        if i == len(forms):
            G = []
            for g in C.minimized_generators():
                assert g.is_point()
                z = [F(int(g.coefficient(a)), int(g.divisor())) for a in h + [y]]
                G.append((*z[:6], z[-1] / 10))
            yield sorted(G, key=lambda z: z[-1])
            return
        L = forms[i]
        for k in [40, 20, 0, -20, -34] + ([80] if start == -200 else []):
            T = ppl.C_Polyhedron(C)
            if k == -34:
                T.add_constraint(L >= -80)
                T.add_constraint(L <= -34)
            else:
                T.add_constraint(L == k)
            if not T.is_empty():
                yield from split(T, i + 1)

    yield from split(P, 0)


def code(G, variable, full):
    bounds = []
    for a in zip(*G):
        i, j = min(a), max(a)
        bounds.append(0 if i <= 0 <= j else min(i * i, j * j))
    if sum(bounds[:6]) + bounds[-1] / 2 > 8:
        return "drop"
    if not variable:
        (z,) = G
        assert {(2 * u) % 2 for u in z[:6]} in ({F(0)}, {F(1)})
        return "regular"
    a, b = G[0][-1], G[-1][-1]
    if a == b == 2:
        return "integer"
    if a == b:
        assert not full and len(G) == 1 and a in (F(7, 3), F(8, 3))
        assert all(q.denominator == 3 for q in G[0][:6])
        return "thirds"
    assert len(G) == 2
    # Characterize affine segments by each absolute coordinate's intercept and slope.
    H = []
    for i, j in zip(G[0][:6], G[1][:6]):
        assert i * j >= 0
        m = (abs(j) - abs(i)) / (b - a)
        H.append((abs(i) - a * m, m))

    def test(*pairs):
        return Counter(H) == Counter(pairs)

    O = [(0, 0)]
    if test(*O * 5, (0, 1)):
        return "single"
    if a >= F("2.7"):
        if test(*O * 5, (-2, 1)):
            return "short"
        if test(*O * 4, (1, 0), (-1, 1)):
            return "double"
    assert not full
    u = F(1, 4)
    if a >= F(34, 15) and all(z < 0 for z in G[0][:6]) and test(*[(0, u)] * 6):
        return "uniform"
    if b <= 2 and test(*[(2 * u, u)] * 6):
        return "large"
    if a >= F(13, 5) and test(*[(u, u)] * 5, (3 * u, -u)):
        return "five"
    v = F(1, 3)
    assert a >= F(61, 30) and test((0, 1), (2 * v, 0), *[(v, 0)] * 4)
    return "mixed"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    layer(3, Q(408))
    layer(4, Q(436050, 143))
    for f in [False, True]:
        for i, j in [(100 * a, 100 * a) for a in range(-2, 3)] + [(170, 283)]:
            counts = Counter(code(G, i != j, f) for G in all_faces(f, i, j))
            n = sum(counts.values())
            counts.pop("drop", None)
            print(
                (0, 2, 4, 6) if f else (0, 2, 5),
                i,
                j,
                "leaves",
                n,
                dict(sorted(counts.items())),
                flush=True,
            )
