"""Direct character and norm checks on finite examples. The proof works for every large n."""

from itertools import product, combinations
from functools import reduce
from operator import xor
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

I = list(range(16))
H = [tuple(i for i in I if (i & a).bit_count() % 2 == b) for a in range(1, 16) for b in (0, 1)]
U = set(range(4))
A6 = {1, 2, 3, 4, 8, 12}
A8 = U | {4, 5, 12, 13}
assert len(H) == 30
assert all(reduce(xor, A) == 0 for A in [U, A6, A8])
assert all(set(h) != A8 for h in H)


def squares(x):
    for a in range(isqrt(x) + 1):
        for b in range(isqrt(x - a * a) + 1):
            t = x - a * a - b * b
            for c in range(isqrt(t) + 1):
                d = isqrt(t - c * c)
                if c * c + d * d == t:
                    return a, b, c, d
    raise AssertionError


def place(y, pos, m, factor=2):
    a = sorted(pos)[:4]
    assert len(a) == 4 and all(y[i] == 0 for i in a)
    for i, w in zip(a, squares(m)):
        y[i] = factor * w
    return y


def freq(n):
    if n % 2 == 1:
        yield place([int(i in A6) for i in I], set(I) - A6, (n - 3) // 2), (1, 0, 0)
        return
    m = (n - 4) // 2
    yield place([int(i in A8) for i in I], set(I) - A8, m), (1, -16, 0)
    z = [int(i in U) for i in I]
    p = (n - 2) // 2
    for a, t in enumerate((p, 0, 0) if p % 2 == 0 else (p - 2, 1, 1), start=1):
        place(z, range(4 * a, 4 * a + 4), t)
    yield z, (1, 240, 0)
    z = [int(i < 8) for i in I]
    if m % 2:
        z[0] = -1
    yield place(z, range(8, 16), m), (1, -16 + 128 * (-1) ** m, -2048 * (-1) ** m)


def sparse(y):
    return tuple((i, t) for i, t in enumerate(y) if t)


def shells():
    S = []
    T = []
    for i, j in combinations(I, 2):
        for a, b in product((-2, 2), repeat=2):
            S.append(((i, a), (j, b)))
    for h in H:
        for signs in product((-1, 1), repeat=8):
            w = tuple(zip(h, signs))
            if sum(signs) % 4 == 0:
                S.append(w)
            else:
                for i in I:
                    if i not in h:
                        for a in (-2, 2):
                            T.append(tuple(sorted(w + ((i, a),))))
    assert len(S) == 4320 and len(T) == 61440 and len(set(S + T)) == 65760
    for q, r in [(S, 4), (T, 6)]:
        for t in q:
            assert sum(a * a for i, a in t) == 2 * r and sum(a for i, a in t) % 4 == 0
    return S, T


def component(W, z):
    k = 0
    for w in W:
        b = sum(z[i] * v for i, v in w)
        assert not b % 2
        k += 1 if b % 4 == 0 else -1
    assert not k % 2
    return k // 2


def check_physical(S, T):
    for n in range(5, 62):
        y = [0] * 16
        rule = n - (n % 2)
        if rule % 4 == 0:
            place(y, range(8, 16), rule // 2)
        else:
            y[:8] = [1] * 8
            y[0] = -1
            place(y, range(8, 14), (rule - 4) // 2)
        assert sum(y) % 4 == 0 and sum(a * a for a in y) == 2 * rule
        if n % 2:
            y[14] += 1
            y[15] -= 1
        assert sum(a * a for a in y) == 2 * n
    for W, x in ((S, [2] + [0] * 15), (T, [-1] + [1] * 7 + [0] * 8)):
        for i in (14, 15):
            y = x[:]
            y[i] = 2
            assert sparse(y) in W
    print("Physical checks passed")


def main():
    S, T = shells()
    check_physical(S, T)
    for n in [3, 5, 6, 7, *range(8, 32)]:
        row = []
        for z, expected in freq(n):
            assert sum(k * k for k in z) == 2 * n
            assert all(sum(z[j] for j in h) % 2 == 0 for h in H)
            v = (1, component(S, z), component(T, z))
            assert v == expected, (n, v, expected)
            row.append(v)
        print(n, *row)
    print("All checks passed")


if __name__ == "__main__":
    main()
