"""Verify the three-point witness by integer Gram matrices and orbit sums."""

from itertools import product
from math import comb, prod
from pathlib import Path
from collections import defaultdict
import lzma, json, sys
from parity import blocks, types, cost, char

if not __debug__:
    raise RuntimeError("Enable assertions")


def gram(F, n):
    assert isinstance(F, list)
    if not F:
        return [[0] * n] * n
    assert all(len(v) == n and all(type(z) == int for z in v) for v in F)
    if "slow" not in sys.argv:
        from flint import fmpz_mat

        R = fmpz_mat(F)
        return [[int(z) for z in row] for row in (R.transpose() * R).tolist()]
    cols = list(zip(*F))
    return [[sum(a * b for a, b in zip(u, v)) for v in cols] for u in cols]


def block(k):
    # For each test space and each pair of rows, give the nonzero
    # coefficients indexed by the types of three edges.
    f = k + 1
    out = []
    raw = []
    weights = []

    def record(triple, w):
        raw.append(triple)
        weights.append(w)

    for i in range(k + 1):
        for j in range(k + 1):
            for h in range(max(i + j - k, 0), min(i, j) + 1):
                record((i, j, i + j - 2 * h), comb(k, i) * comb(i, h) * comb(k - i, j - h))
        for t in [(i, f, f), (f, i, f), (f, f, i)]:
            record(t, (1 << k) * comb(k, i))
    assert len(set(raw)) == len(raw) == len(weights)
    assert sum(weights) == 4 ** (k + 1)
    for level in list(range(k // 2 + 1)) + list(range(-1, -k - 1, -1)):
        rows = [f] if level < 0 else list(range(level, k + 1 - level)) + ([f] if level == 0 else [])
        matrix = []
        for i, j in product(rows, repeat=2):
            line = []
            for h, (a, b, c) in enumerate(raw):
                if (a, b) != (i, j):
                    continue
                if level == 0:
                    val = weights[h]
                elif level < 0:
                    v = -level
                    val = sum((-1) ** d * comb(v, d) * comb(k - v, c - d) for d in range(c + 1))
                else:
                    l = level
                    r = k - 2 * l
                    x, y = i - l, j - l
                    val = 0
                    for p in range(max(x + y - r, 0), min(x, y) + 1):
                        z = c - x - y + 2 * p
                        if z % 2 == 0 and 0 <= z <= 2 * l:
                            val += (
                                (-1) ** (z // 2)
                                * comb(l, z // 2)
                                * comb(r, x)
                                * comb(x, p)
                                * comb(r - x, y - p)
                            )
                if val:
                    line.append((h, val))
            matrix.append(line)
        out.append((len(rows), matrix))
    return raw, weights, out


def expand(all_blocks, tests):
    comps = list(product(*(b[2] for b in all_blocks)))
    assert len(comps) == len(tests)
    p, q, r = [len(u[0]) for u in all_blocks]
    left = [0] * (p * q * r)
    right = left.copy()
    for ((a, A), (b, B), (c, C)), pair in zip(comps, tests):
        n = a * b * c
        F, G = pair
        U, V = gram(F, n), gram(G, n)
        for i, j, l in product(range(a), range(b), range(c)):
            x = (i * b + j) * c + l
            for ii, jj, ll in product(range(a), range(b), range(c)):
                y = (ii * b + jj) * c + ll
                v = V[x][y]
                u = U[x][y] - v
                if u == v == 0:
                    continue
                for (s, g), (t, h), (w, z) in product(A[i * a + ii], B[j * b + jj], C[l * c + ll]):
                    d = (s * q + t) * r + w
                    m = g * h * z
                    left[d] += u * m
                    right[d] += v * m
    return left, right


def ceildiv(a, b):
    return -((-a) // b)


def verify(file):
    with lzma.open(file, "rt") as stream:
        data = json.load(stream)
    h = data["odd"]
    Y = data["fourier"]
    L = data["phi"]
    n = len(types)
    assert type(h) == int and h >= 0
    assert len(L) == len(Y) == n and all(type(x) == int for x in Y + L)
    assert min(Y) >= 0
    all_blocks = [block(k) for k in blocks]
    U, V = expand(all_blocks, data["tests"])
    print("ordered orbit types", len(U), flush=True)
    mi = [prod(comb(k, i) if i <= k else 1 << k for k, i in zip(blocks, q)) for q in types]
    assert sum(mi) == 2**19
    ok = [cost(q) >= 4 for q in types]
    D = [0] * n
    mass = defaultdict(int)
    gap = defaultdict(int)
    configs = [list(zip(a, w)) for a, w, _ in all_blocks]
    for j, ((a, u), (b, v), (c, w)) in enumerate(product(*configs)):
        s, t, r = [(a[i] * 6 + b[i]) * 10 + c[i] for i in range(3)]
        D[r] += V[j]
        if min(s, t, r) == 0:
            D[max(s, t, r)] += U[j]
        elif ok[s] and ok[t] and ok[r]:
            key = tuple(sorted((s, t, r)))
            mass[key] += u * v * w
            gap[key] += U[j] - L[r] * u * v * w
    assert len(gap) == 65659
    delta = max(ceildiv(z, mass[key]) for key, z in gap.items())
    print("valid distinct-vertex triangle types", len(gap), "correction", delta)
    for key in gap:
        assert gap[key] <= delta * mass[key]

    def F(q):
        return sum(
            y * prod(char(k, j, d) for k, j, d in zip(blocks, r, q)) for r, y in zip(types, Y) if y
        )

    b = max(
        ceildiv(D[i], mi[i]) + 4094 * (L[i] + delta) + F(q) + h * (cost(q) % 2)
        for i, q in enumerate(types)
        if ok[i]
    )
    G = D[0] + F(types[0]) + 4095 * b
    print("constant", D[0] + F(types[0]), "slope", b)
    print("odd coefficient", h, "64G - 63h", 64 * G - 63 * h)
    assert 64 * G < 63 * h
    assert 0 <= G and 0 < h
    print("mean odd degree below", ceildiv(10**9 * G, h), "/ 1000000000")
    print("Three-point certificate passed.")


if __name__ == "__main__":
    verify(Path(__file__).with_name("witness.json.xz") if len(sys.argv) < 2 else sys.argv[1])
