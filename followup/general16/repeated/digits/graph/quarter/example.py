"""Verify the mass-68 example by exact operations in L/2L.

Work with twice the actual vectors to have integer coordinates.
"""

from itertools import combinations, product


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def in_L(x):
    return all(sum(y) % 4 == 0 and all((z - y[0]) % 2 == 0 for z in y) for y in [x[:8], x[8:]])


def image(x, t=1):
    y = []
    for i in range(0, 16, 2):
        a, b = x[i : i + 2]
        y.extend([a - t * b, t * a + b])
    return tuple(y)


def in_A(x):
    r = image(x, -1)
    return all(a % 2 == 0 for a in r) and in_L([a // 2 for a in r])


def basis8():
    # A basis of D8, replace the first difference by the half vector
    # (coefficient of the first difference in twice that vector is one).
    out = []
    for i in range(1, 7):
        a = [0] * 8
        a[i : i + 2] = [2, -2]
        out.append(a)
    out.extend([[0] * 6 + [2, 2], [1] * 8])
    return out


if __name__ == "__main__":
    gen = [tuple(a + [0] * 8) for a in basis8()] + [tuple([0] * 8 + a) for a in basis8()]
    one = [2] + [0] * 7
    b1 = tuple(one * 2)
    c1 = tuple([1] * 8 + [0] * 8)
    b2 = tuple([0] * 4 + [1] * 4 + one)
    c2 = tuple(2 * int(i in (1, 4)) for i in range(16))
    U = [b1, c1, b2, c2]
    assert all(in_L(x) and in_L(image(x)) and in_L(image(x, -1)) for x in gen)
    assert all(in_A(add(x, x)) and dot(x, x) == 8 for x in U)
    assert in_L(c1) and in_L(c2)
    assert all(dot(x, image(y)) % 4 == 0 for x in U for y in gen)
    print("Pairwise squared distances modulo four")
    for x in U:
        row = []
        for y in U:
            z = sub(x, y)
            assert dot(z, z) % 4 == 0
            row.append(dot(z, z) // 4 % 4)
        print(*row)
    assert [(i, j) for i, j in combinations(range(4), 2) if dot(U[i], U[j]) % 4] == [(0, 1), (2, 3)]
    for i in (0, 2):
        z = sub(U[i], U[i + 1])
        assert dot(z, z) == 12
    V = (0,) * 16
    words = [V]
    for v in gen:
        words.extend([add(w, v) for w in words])
    # Each word is one representative of L/2L.
    H = [x for x in words if dot(x, b1) % 4 == 0 and dot(x, b2) % 4 == 0]
    assert len(H) == 1 << 14
    assert sum(map(in_A, words)) == 256
    assert sum(map(in_A, H)) == 256
    print("Residues of H and A", len(H), 256)
    print("Mass", (len(H) + 4 * 256) // 256, "largest even part", (len(H) + 2 * 256) // 256)
