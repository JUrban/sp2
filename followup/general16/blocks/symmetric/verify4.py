"""Integer proof for four equal blocks by direct polynomial expansion."""

from itertools import product, permutations, combinations, combinations_with_replacement
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb, factorial, prod
from pathlib import Path
import lzma, json, sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "last"))
from verify import block, gram, ceildiv
from parity import char

if not __debug__:
    raise RuntimeError("Assertions required")


def comp(total, parts):
    if parts == 1:
        yield (total,)
        return
    for i in range(total + 1):
        for v in comp(total - i, parts - 1):
            yield (i,) + v


@lru_cache(None)
def ingredient(count, level):
    # Return the monomial expansion of each pair of rows of each test.
    dims = (6, 3, 1, 1, 1, 1, 1)
    d = dims[level]
    start = sum(x * x for x in dims[:level])
    output = []
    for shape in reversed(list(comp(count, d))):
        if any(a < b for a, b in zip(shape, shape[1:])):
            continue
        L = [n for n in shape if n]
        cols = [[sum(L[:i]) + j for i, n in enumerate(L) if n > j] for j in range(L[0])]
        signs = []
        for C in product(*(permutations(c) for c in cols)):
            p = [0] * count
            for col, sigma in zip(cols, C):
                for i, t in zip(col, sigma):
                    p[i] = t
            sign = (-1) ** sum(p[i] > p[j] for i, j in combinations(range(count), 2))
            signs.append((p, sign))
        tableaux = []
        for T in product(*(combinations_with_replacement(range(d), n) for n in L)):
            t = sum(T, ())
            if not all(t[i] < t[j] for col in cols for i, j in zip(col, col[1:])):
                continue
            rows = [sum(r, ()) for r in product(*(sorted(set(permutations(a))) for a in T))]
            right = Counter()
            for v in rows:
                for p, sign in signs:
                    right[tuple(v[j] for j in p)] += sign
            tableaux.append((rows, right))
        terms = {}
        for i, (rows, _) in enumerate(tableaux):
            for j, (_, right) in enumerate(tableaux):
                coeff = Counter()
                for a in rows:
                    for b, r in right.items():
                        if r:
                            key = tuple(sorted(start + d * x + y for x, y in zip(a, b)))
                            coeff[key] += r
                terms[i, j] = [(w, c) for w, c in coeff.items() if c]
        output.append((len(tableaux), terms))
    return output


def polynomials(tests):
    left = defaultdict(int)
    right = defaultdict(int)
    tests = iter(tests)
    num = 0
    for counts in comp(4, 7):
        lists = [ingredient(n, k) for k, n in enumerate(counts) if n]
        for choice in product(*lists):
            num += 1
            X, Y = next(tests)
            indices = list(product(*(range(d) for d, _ in choice)))
            n = len(indices)
            U, V = gram(X, n), gram(Y, n)
            for i, I in enumerate(indices):
                for j, J in enumerate(indices):
                    v = V[i][j]
                    u = U[i][j] - v
                    if not (u or v):
                        continue
                    for term in product(*(P[a, b] for (_, P), a, b in zip(choice, I, J))):
                        key = sum((a for a, r in term), ())
                        r = prod(b for a, b in term)
                        left[key] += r * u
                        right[key] += r * v
    assert num == 284 and next(tests, None) is None
    print("pairs of test matrices", num, flush=True)
    return left, right


def substitute(left, right, maps):
    U = defaultdict(int)
    V = defaultdict(int)
    for idx, u in left.items():
        v = right[idx]
        if not (u or v):
            continue
        a, b, c, d = idx
        for (i, p), (j, q), (s, r), (t, w) in product(maps[a], maps[b], maps[c], maps[d]):
            key = tuple(sorted((i, j, s, t)))
            z = p * q * r * w
            U[key] += z * u
            V[key] += z * v
    return U, V


def mult(w):
    return factorial(len(w)) // prod(factorial(k) for k in Counter(w).values())


def verify(filename):
    with lzma.open(filename, "rt") as f:
        data = json.load(f)
    h = data["odd"]
    F = data["fourier"]
    L = data["phi"]
    assert len(F) == len(L) == 126 and all(type(z) == int for z in F + L + [h])
    assert min(F) >= 0 and h > 0
    raw, weights, T = block(4)
    left, right = polynomials(data["tests"])
    U, V = substitute(left, right, [v for d, g in T for v in g])
    print("orbit substitution complete", flush=True)
    types = list(combinations_with_replacement(range(6), 4))
    ids = {q: i for i, q in enumerate(types)}
    costs = [sum(1 if i == 5 else i for i in q) for q in types]
    m = [mult(q) * prod(16 if i == 5 else comb(4, i) for i in q) for q in types]
    assert sum(m) == 2**20
    Q = {r: i for i, r in enumerate(raw)}
    perm = [[Q[tuple(t[i] for i in p)] for t in raw] for p in permutations(range(3))]
    D = [0] * 126
    deficit = defaultdict(int)
    total = defaultdict(int)
    for w in combinations_with_replacement(range(50), 4):
        T = [ids[tuple(sorted(t))] for t in zip(*(raw[j] for j in w))]
        D[T[2]] += V[w]
        if min(T) == 0:
            D[max(T)] += U[w]
        elif min(costs[j] for j in T) >= 4:
            mass = mult(w) * prod(weights[j] for j in w)
            a, b, c, d = w
            key = min(tuple(sorted((p[a], p[b], p[c], p[d]))) for p in perm)
            deficit[key] += U[w] - L[T[2]] * mass
            total[key] += mass
    assert len(deficit) == 42082
    delta = max(ceildiv(z, total[r]) for r, z in deficit.items())
    print("valid distinct-vertex triangle types", len(deficit), "correction", delta)

    def pair(q):
        return sum(
            y * sum(prod(char(4, i, j) for i, j in zip(p, q)) for p in permutations(r))
            for r, y in zip(types, F)
            if y
        )

    b = max(
        ceildiv(D[i], m[i]) + 4094 * (L[i] + delta) + pair(q) + h * (costs[i] % 2)
        for i, q in enumerate(types)
        if costs[i] >= 4
    )
    A = D[0] + pair(types[0])
    G = A + 4095 * b
    print("constant", A, "slope", b)
    print("odd coefficient", h, "16G - 15h", 16 * G - 15 * h)
    print("mean odd degree ceiling times 1e9", ceildiv(10**9 * G, h))
    assert 0 <= 16 * G < 15 * h
    print("Odd-degree check passed.")


if __name__ == "__main__":
    verify(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("witness.json.xz"))
