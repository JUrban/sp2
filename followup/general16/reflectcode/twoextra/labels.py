"""Independent finite checks of the kernel identities and companion shares."""

from rad import PAIR, TRI, Code, Q
from pathlib import Path
from itertools import product


def run(F, h):
    n = h - 1
    assert (h == F.h == 8) or h >= F.h == 16
    A = {0: 0, 3 * h: 2}
    for i in range(1, h):
        A[i] = 1
        A[h + i] = A[2 * h + i] = 3
    assert len(A) == 3 * h - 1
    excluded = set(range(4 * h)) - A.keys()
    assert excluded == {h, 2 * h} | set(range(3 * h + 1, 4 * h))
    assert {x ^ y for x, y in product([*range(1, h), h, 2 * h], repeat=2)} == set(A)
    pairs = {
        (min(A[x], A[y]), max(A[x], A[y]), A[x ^ y]) for x, y in product(A, repeat=2) if x ^ y in A
    }
    assert sorted(pairs) == list(PAIR) and {tuple(sorted(v)) for v in pairs} == set(TRI)

    # Check all character sums against the four types, including both signs.
    for a in range(4 * h):
        weights = [0] * 4
        for x, i in A.items():
            weights[i] += (-1) ** ((a & x).bit_count())
        r = -1 if a % h else n
        sx, sy = (-1 if a & p else 1 for p in (h, 2 * h))
        assert weights == [1, r, sx * sy, r * (sx + sy)]

    # For each orbit of a fixed long label d, maximize total charge over
    # pairwise incompatible vertices. Different lifts give the same graph.
    maxima = []
    for d in (0, 1, 3 * h, h + 1):
        vert = [x for x in A if x ^ d in A and x <= x ^ d]
        cost = {x: F.share(A[x], A[x ^ d], A[d]) for x in vert}

        def mx(V):
            if not V:
                return Q(0)
            x = V[0]
            N = [y for y in V[1:] if (x ^ y in excluded or x ^ y ^ d in excluded)]
            return max(mx(V[1:]), cost[x] + mx(N))

        maxima.append(mx([x for x in vert if cost[x] > 0]))
    assert maxima == [1] * 4

    # Compare one copy of each actual block pattern with the tensor lift.
    signatures = set()
    for x, y in product(A, repeat=2):
        i, j = A[x], A[y]
        s, t = (1 if v // h == 1 else -1 for v in (x, y))
        r = 1 if x % h == y % h else -F.t
        signatures.add((i, j, s * t, r, A.get(x ^ y, -1)))
    for l in range(F.p + 1):
        P, W, T = F.P[l], F.W[l], F.T[l]
        for i, j, sign, r, out in signatures:
            B = F.mat(i, j, l)
            C = F.matrix(i, j, out, l) if out >= 0 else [[0] * F.k for _ in range(F.k)]
            for a, b in product(range(F.k), repeat=2):
                v = B[a][b]
                if (i, j) == (1, 1):
                    v += r * P[a][b]
                if {i, j} == {1, 3}:
                    v -= r * B[a][b]
                if (i, j) == (3, 3):
                    v += r * W[a][b] + sign * (B[a][b] + F.t * (T[a][b] - W[a][b]) + r * T[a][b])
                assert v == C[a][b]
    print(
        "Subspace order",
        h,
        "allowed labels",
        len(A),
        "distinct pair tests",
        len(pairs),
        "lifted block patterns",
        len(signatures),
        "four maximal charges",
        *maxima,
    )


if __name__ == "__main__":
    for h in (8, 16, 32, 64):
        run(Code(Path(__file__).with_name("nine.json" if h == 8 else "larger.json")), h)
