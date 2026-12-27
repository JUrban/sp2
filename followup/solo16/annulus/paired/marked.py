"""Check the marked-line coefficient by exact tensor Bernstein interpolation."""

from flint import fmpq as Q, fmpq_mat as Matrix
from functools import cache
from pathlib import Path
from math import comb
import json

rec = json.loads(Path(__file__).with_name("marked.json").read_text())
scale = rec["denom"]
assert scale == 10**14 and rec["d"] == 6 and rec["n"] == 3
price = Q(rec["price"], 10**5)
total = Q(rec["target"], 10**5)
assert price == Q(1, 100) and total == Q(216124, 100)
M = [Matrix(m) / scale for m in rec["M"]]
c = Matrix([rec["V"]]) / scale


def positive(A, n):
    assert A == A.transpose() and A.nrows() == n
    for i in range(1, n + 1):
        assert Matrix([[A[u, v] for u in range(i)] for v in range(i)]).det() > 0


def test_psd():
    assert len(M) == 7 and c.ncols() == 8
    H = Matrix([[total] + c.tolist()[0]] + [[c[0, i]] + M[0].tolist()[i] for i in range(8)])
    positive(H, 9)
    for j in range(1, 7):
        positive(M[j], 8 - j % 2)
    print("Seven positive definite matrices including the augmented constant block")


@cache
def values(a, j, bad):
    r = j % 2
    if not bad:
        return Matrix([[Q(i == a) for i in range(r, 8)]])
    t = 2 * a * a - 1
    return Matrix([[Q(0)] * (5 - r) + [a**r * v for v in [1, t, 2 * t * t - 1]]])


def L(a, b, t, ma, mb):
    z = t / Q(4) - a * b / 32
    u = (1 - a * a / 32) * (1 - b * b / 32)
    g = [Q(1), z]
    for j in range(1, 6):
        g.append(((2 * j + 13) * z * g[j] - j * u * g[j - 1]) / (13 + j))
    return sum(
        g[j] * (values(a, j, ma) * M[j] * values(b, j, mb).transpose())[0, 0] for j in range(7)
    )


def diag(a, ma):
    return -(1 + price * ma + 2 * (c * values(a, 0, ma).transpose())[0, 0] + L(a, a, 4, ma, ma))


@cache
def interp(n):
    x = [Q(i, n) for i in range(n + 1)]
    return Matrix([[comb(n, k) * u**k * (1 - u) ** (n - k) for k in range(n + 1)] for u in x]).inv()


def split(A):
    def midpoint(A):
        return [(x + y) / 2 for x, y in zip(A, A[1:])]

    left = []
    right = []
    for row in A:
        v = []
        w = []
        while row:
            v.append(row[0])
            w.append(row[-1])
            row = midpoint(row)
        left.append(v)
        right.append(w[::-1])
    return left, right


def certify(A, dim, depth=0):
    assert depth < 32
    if min(map(min, A)) > 0:
        return 1
    assert min(A[0][0], A[0][-1], A[-1][0], A[-1][-1]) > 0
    if dim == 2:
        A = list(zip(*A))
    return sum(certify(B, dim, depth + 1) for B in split(A))


def sign(f, n, dim=1):
    xs = [Q(i, n) for i in range(n + 1)]
    M = interp(n)
    if dim == 1:
        A = Matrix([[f(t) for t in xs]]) * M.transpose()
    else:
        A = M * Matrix([[f(t, s) for s in xs] for t in xs]) * M.transpose()
    return certify(A.tolist(), dim)


def check():
    test_psd()
    boxes = sign(lambda x: diag(x, 1), 20)
    singles = 0
    for a0 in range(5):
        a = Q(a0)
        assert diag(a, 0) > 0
        for t in range(-2, 3):
            for b0 in range(a0, 5):
                b = Q(b0)
                if (8 * t - a * b) ** 2 > (32 - a * a) * (32 - b * b):
                    continue
                assert L(a, b, t, 0, 0) < 0
                singles += 1
            if (a0 == 3 and abs(t) == 2) or (a0 == 4 and t):
                continue
            boxes += sign(lambda x: -L(a, x, t, 0, 1), 10)
    for t in range(-2, 3):
        boxes += sign(lambda a, b: -L(a, b, t, 1, 1), 10, 2)
    assert total - 2160 < 125 * price
    assert total - 2159 <= 224 * price and 224 * price > 1
    print(singles, "isolated off-diagonal signs and 5 diagonal signs")
    print("Marked terms checked in", boxes, "Bernstein boxes")
    print("At most 224 marked lines per missing line when at least one is missing")


if __name__ == "__main__":
    check()
