"""Independent check by counting ordered pairs of actual binary words.

All large arrays in the witness calculations have Python integer entries.
No floating point calculations are used.
"""

from collections import Counter
from itertools import product, permutations
from fractions import Fraction
from pathlib import Path
import lzma, json
import numpy as np
from flint import fmpz_mat

if not __debug__:
    raise RuntimeError("Assertions required")
root = Path(__file__).parent
ks = (4, 4, 8)
Q = list(product(*(range(k + 2) for k in ks)))
n = len(Q)


def d(k, x, y=0):
    return k + 1 if (x ^ y) >> k else (x ^ y).bit_count()


def one(k):
    N = 1 << k
    M = 2 * N
    rows = list(range(k // 2 + 1)) + list(range(-1, -k - 1, -1))

    # Each word has at most one nonzero entry per level.
    def terms(y):
        if y >= N:
            yield 0, k + 1, 1
            for i in range(1, k + 1):
                yield -i, 0, (-1) ** ((y & ((1 << i) - 1)).bit_count())
        else:
            c = y.bit_count()
            yield 0, c, 1
            value = 1
            for i in range(1, k // 2 + 1):
                value *= (y & 1) - ((y >> 1) & 1)
                if not value:
                    break
                yield i, c - i, value
                y >>= 2

    table = [dict((j, (i, v)) for j, i, v in terms(y)) for y in range(M)]
    dimensions = [1 + max(t[j][0] for t in table if j in t) for j in rows]
    norms = [N if j < 0 else 1 << j for j in rows]
    coord = []
    slices = []
    for j, m in zip(rows, dimensions):
        slices.append(slice(len(coord), len(coord) + m * m))
        coord.extend(((j, a, b) for a, b in product(range(m), repeat=2)))
    pos = {r: i for i, r in enumerate(coord)}
    mat = Counter()
    w = Counter()
    for x, y in product(range(M), repeat=2):
        t = (d(k, x), d(k, y), d(k, x, y))
        w[t] += 1
        for j, (a, b) in table[x].items():
            if j in table[y]:
                u, v = table[y][j]
                mat[t, pos[j, a, u]] += b * v
    C = np.array([[int(mat[r, i]) for i in range(len(coord))] for r in w], object)
    for r, z in zip(slices, norms):
        assert np.all(C[:, r] % z == 0)
        C[:, r] //= z
    return list(w.items()), dimensions, slices, C


def product_gram(tests, items):
    mat = np.zeros(tuple(len(a[3]) for a in items) + (2,), object)
    groups = list(product(*[range(len(g[1])) for g in items]))
    assert len(groups) == len(tests)
    for code, (F, H) in zip(groups, tests):
        dims = tuple(b[1][i] for i, b in zip(code, items))
        sel = tuple(b[2][i] for i, b in zip(code, items))
        for j, V in enumerate((F, H)):
            if not V:
                continue
            assert all(
                len(row) == dims[0] * dims[1] * dims[2] and all(type(z) == int for z in row)
                for row in V
            )
            T = fmpz_mat(V)
            U = np.array((T.transpose() * T).tolist(), object)
            U = np.frompyfunc(int, 1, 1)(U).reshape(dims + dims)
            mat[sel + (j,)] = U.transpose(0, 3, 1, 4, 2, 5).reshape(tuple(v * v for v in dims))
    for axis, (_, _, _, T) in enumerate(items):
        old = mat.swapaxes(0, axis)
        new = np.zeros_like(old)
        for t in range(len(T)):
            for h in np.flatnonzero(T[t]):
                new[t] += T[t, h] * old[h]
        mat = new.swapaxes(0, axis)
    return mat.reshape(-1, 2)


def distance(q):
    return sum(k // 4 if h > k else h for h, k in zip(q, ks))


def words(k):
    return Counter(d(k, i) for i in range(2 << k))


def pairmat(k):
    # Evaluate all binary Walsh functions on representatives.
    L = []
    for j in range(k + 2):
        if j == 0:
            L.append([1] * (k + 2))
        elif j > k:
            L.append([1] * (k + 1) + [-1])
        else:
            weights = [i for i in range(1 << k) if i.bit_count() == j]
            L.append(
                [
                    sum((-1) ** ((i & ((1 << t) - 1)).bit_count()) for i in weights)
                    for t in range(k + 1)
                ]
                + [0]
            )
    return np.array(L, object)


def parity(J):
    # Enumerate differences including possible parities across unlike sectors.
    def possible(i, k):
        return [(0, i % 2)] if i <= k else [(1, 0), (1, 1)]

    def code(L):
        return sum((b + 8 * p) << i for i, (b, p) in enumerate(L))

    allowed = {
        q: {code(L) for L in product(*(possible(i, k) for i, k in zip(q, ks)))}
        for q in Q
        if distance(q) >= 4
    }

    def sq(x):
        return sum((k // 4 if (x >> i) & 1 else (x >> (i + 3)) & 1) for i, k in enumerate(ks)) % 2

    tests = []
    for B, F in json.loads((root / "parity.json").read_text()):
        assert (
            B in (2048, 4096)
            and F[0] > 0
            and len(F) == n
            and all(type(t) == int and t >= 0 for t in F)
        )
        val = np.array(F, object) @ J
        assert val[0] <= B * F[0]
        bad = set()
        for q, z in zip(Q, val):
            if q in allowed and (z > 0 or z == 0 and B == 4096 and distance(q) % 2):
                bad.update(allowed[q])
        tests.append((B, bad))
    planes = set()
    for i, j in product(range(64), repeat=2):
        T = frozenset([0, i, j, i ^ j])
        if len(T) < 4 or any(sq(m) for m in T):
            continue
        planes.add(T)
        H = {r for r in range(64) if all(sq(r ^ m) == sq(r) for m in T)}
        assert any(not (bad & (T if B == 2048 else H)) for B, bad in tests)
    assert len(planes) == 105
    print("Independent parity check", len(planes), "planes")


def verify():
    J = np.kron(np.kron(pairmat(4), pairmat(4)), pairmat(8))
    parity(J)
    with lzma.open(root / "witness.json.xz", "rt") as f:
        data = json.load(f)
    h = data["odd"]
    F = data["fourier"]
    L = data["phi"]
    assert (
        len(L) == len(F) == n
        and type(h) == int
        and h > 0
        and all(type(t) == int for t in L + F)
        and min(F) >= 0
    )
    values = np.array(F, object) @ J
    reps = [one(k) for k in ks]
    H = product_gram(data["tests"], reps)
    mult = [words(k) for k in ks]
    m = [mult[0][i] * mult[1][j] * mult[2][w] for i, j, w in Q]
    idx = dict(zip(Q, range(n)))
    legal = {i for i, q in enumerate(Q) if distance(q) >= 4}
    const = [0] * n
    coefficients = {}
    for ((a, p), (b, q), (c, r)), (u, v) in zip(product(*[g[0] for g in reps]), H, strict=True):
        t = tuple(idx[h] for h in zip(a, b, c))
        const[t[2]] += v
        if not all(t):
            const[max(t)] += u - v
        elif legal.issuperset(t):
            coefficients[t] = Fraction(int(u - v), p * q * r) - L[t[2]]
    # Bound by averaging over every ordered permutation, including repeats.
    residue = []
    while coefficients:
        a = next(reversed(coefficients))
        O = list(permutations(a))
        residue.append(sum(coefficients[r] for r in O) / 6)
        for r in set(O):
            del coefficients[r]
    top = max(residue)
    print("independent triple maximum", top, "over", len(residue), "types")
    B = max(
        Fraction(int(const[i]), m[i]) + values[i] + h * (distance(Q[i]) % 2) + 4094 * (L[i] + top)
        for i in legal
    )
    upper = (const[0] + values[0] + 4095 * B) / h
    print("exact mean upper bound", upper)
    assert 0 <= upper < Fraction(821, 1000) < Fraction(63, 64)
    print("Both independent tests passed.")


if __name__ == "__main__":
    verify()
