"""Integer proof of the larger-window obstructions. All coordinates doubled."""

from itertools import combinations
from functools import reduce
from operator import xor

if not __debug__:
    raise RuntimeError("Enable assertions")


def norm(x):
    return sum(t * t for t in x)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def allowed(x, y):
    return norm(x) + norm(y) - 2 * dot(x, y) >= 16


def grid(x):
    return sum(x) % 4 == 0 and any(
        all((v - (i & h).bit_count() - c) % 2 == 0 for i, v in enumerate(x))
        for h in range(16)
        for c in range(2)
    )


def in_B(x):
    a = x[0] % 2
    return (
        all(t % 2 == a for t in x)
        and sum(x) % 4 == 0
        and reduce(xor, (i for i, t in enumerate(x) if (t - a) % 4), 0) == 0
    )


def add(x, y):
    return tuple(u + v for u, v in zip(x, y))


def sub(x, y):
    return tuple(u - v for u, v in zip(x, y))


def members(d, s):
    # All lifts with half convention a, residual syndrome b, parity p.
    assert grid(d)
    row = [0] * 16

    def visit(i, r, p, b):
        if i == 16:
            if r == p == b == 0:
                x = tuple(row)
                assert in_B(sub(x, d)) and norm(x) == 4 * s
                yield x
            return
        for x in range(-4 + (d[i] + a) % 2, 5, 2):
            if x * x > r:
                continue
            row[i] = x
            odd = ((x - d[i] - a) // 2) % 2
            yield from visit(i + 1, r - x * x, p ^ odd, b ^ (i * odd))

    for a in range(2):
        yield from visit(0, 4 * s, 0, 0)


def filter_cross(L, Y):
    # Two lists of fixed norms. Pairs in one coset automatically
    # have distance >=2 for distinct points.
    if not Y or not L or in_B(sub(L[0], Y[0])):
        return L
    z = (norm(L[0]) + norm(Y[0]) - 16) // 2
    return [x for x in L if all(dot(x, y) <= z for y in Y)]


A = [
    tuple(0 if i % 2 else (-1) ** (((i ^ 12) >> 2 & j).bit_count()) for i in range(16))
    for j in range(4)
]
B = [
    tuple(-2 if i == 12 + 2 * j else s if i == 1 + 2 * j else 0 for i in range(16))
    for j in range(2)
    for s in (-2, 2)
]
a, b = A[0], B[0]
c = add(a, b)
assert all(in_B(sub(x, a)) for x in A) and all(in_B(sub(x, b)) for x in B)
assert all(norm(x) == 8 for x in A + B) and all(allowed(x, y) for x, y in combinations(A + B, 2))
Y = list(members(c, 3))
Z = list(members(c, 5))
U = list(members(a, 4))
V = list(members(b, 4))
for T, n in zip([Y, Z, U, V], [512, 18432, 3840, 3840]):
    assert len(set(T)) == len(T) == n
for k in (4, 1):
    P = A + B[:k]
    Q = filter_cross(filter_cross(Y, A), B[:k])
    if k == 1:
        R = filter_cross(filter_cross(U, B[:k]), Q)
        S = filter_cross(filter_cross(filter_cross(V, A), Q), R)
    else:
        R = S = []
    T = filter_cross(filter_cross(filter_cross(filter_cross(Z, A), B[:k]), R), S)
    print("counts", len(P), len(Q), len(R), len(S), len(T))
    if k == 4:
        assert (len(P), len(Q), len(T)) == (8, 400, 18304)
    else:
        assert (len(P), len(Q), len(R), len(S), len(T)) == (5, 436, 420, 66, 15628)
print("PASS")
