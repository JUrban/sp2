from collections import Counter
from itertools import product

W = range(16)


def mask(p):
    return sum(int(p(i)) << i for i in W)


R = sorted(mask(lambda i: ((a & i).bit_count() ^ b) & 1) for a, b in product(W, range(2)))


def reduce_all():
    return [min(p ^ h for h in R) for p in range(1 << 16)]


reduce = reduce_all()


def permutation(f):
    a = [0] * (1 << 16)
    for i in W:
        A = 1 << i
        v = 1 << f(i)
        for j in range(A):
            a[A + j] = a[j] + v
    assert len(set(a)) == 1 << 16 and {a[c] for c in R} == set(R)
    return a


perms = [
    permutation(f)
    for f in (lambda i: i ^ 1, lambda i: i ^ ((i >> 1) & 1), lambda i: (i * 2) % 16 + i // 8)
]


def edges(x):
    c, p, t = x
    for A in perms:
        yield A[c], reduce[A[p]], t
    E = 15
    assert (c & E).bit_count() % 2 == 0
    yield c, reduce[p ^ (c & E)], (t + (c & E).bit_count() // 2 + (p & E).bit_count()) % 2


def orbits():
    V = {
        (c, p, t)
        for c in R
        for p in range(1 << 16)
        if p.bit_count() % 2 == 0 and p == reduce[p]
        for t in (0, 1)
    }
    assert len(V) == 65536
    while V:
        a = min(V)
        q = [a]
        V.remove(a)
        for x in q:
            for y in edges(x):
                if y in V:
                    V.remove(y)
                    q.append(y)
        yield a, len(q)


def short(x):
    c, p, t = x
    for h in R:
        k = p ^ h
        rows = [
            tuple(j for j in range(-5, 6) if (j - ((c >> i) & 1) - 2 * ((k >> i) & 1)) % 4 == 0)
            for i in W
        ]
        left = [0] * 17
        for i in reversed(W):
            left[i] = left[i + 1] + min(j * j for j in rows[i])

        def search(i, u, s):
            if i == 16:
                if (sum(u) - c.bit_count()) % 8 == 4 * t:
                    yield u
                return
            if s + left[i] >= 32:
                return
            for j in rows[i]:
                if s + j * j + left[i + 1] < 32:
                    yield from search(i + 1, u + (j,), s + j * j)

        yield from search(0, (), 0)


def lookup(d):
    c = mask(lambda i: d[i] & 1)
    assert c in R
    a = [z // 2 for z in d]
    p = mask(lambda i: a[i] & 1)
    assert not sum(a) % 2
    return c, reduce[p], (sum(a) // 2) & 1


def determinant(rows):
    # Unimodular row operations give a triangular basis of the row lattice.
    A = [list(a) for a in rows]
    det = 1
    for i in W:
        for j in range(i + 1, len(A)):
            while A[j][i]:
                q = A[i][i] // A[j][i]
                A[i], A[j] = A[j], [x - q * y for x, y in zip(A[i], A[j])]
        assert A[i][i]
        det *= abs(A[i][i])
    assert all(not any(a) for a in A[16:])
    return det


def check(x):
    A = list(short(x))
    assert A and len(set(A)) == len(A)
    assert all(lookup(z) == x for z in A)
    assert set(A) == {tuple(-a for a in b) for b in A}

    def square(t):
        k = sum(v * v for v in t)
        assert 0 < k < 32 and k % 4 == 0
        return k // 4

    amount = sorted(Counter(map(square, A)).items())
    V = [tuple((a - b) // 2 for a, b in zip(z, A[0])) for z in A]
    for u in V:
        lookup(u)
    det = determinant(V)
    assert det % 4096 == 0
    ix = det // 4096
    if ix == 2:
        assert amount == [(2, 2), (6, 280)]
        v = next(t for t in A if square(t) == 2)
        assert any((v[i] + v[j]) % 2 for i in W for j in W) or any(
            sum(v[i] for i in W if d >> i & 1) % 4 for d in R
        )
    if ix == 32:
        assert amount == [(4, 32)]
        v = A[0]
        assert all((v[i] + v[j]) % 2 == 0 for i in W for j in W)
        assert all(sum(v[i] for i in W if d >> i & 1) % 4 == 0 for d in R)
    assert ix in (1, 2, 32)
    return ix, amount


def run():
    total = Counter()
    for x, n in orbits():
        if x == (0, 0, 0):
            assert n == 1
            continue
        ix, nums = check(x)
        print(x, "orbit", n, "index", ix, "doubled norms", nums)
        total[ix] += n
    assert total == {1: 63240, 2: 2160, 32: 135}
    print("Index counts", sorted(total.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
