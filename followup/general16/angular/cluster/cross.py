"""Second check with integer polynomial arithmetic (python-flint).

Coordinates are the common mean on matched pairs and the actual two endpoint
entries, instead of the mean and the two free deviations used in check.py.
"""

from flint import fmpz_poly as Poly
from itertools import permutations

x = Poly([0, 1])
p = x + 5
r = 2 * p - 1
q = 4 * p - 1
zero = Poly([0])
one = Poly([1])


def outer(a, b):
    return [[u * v for v in b] for u in a]


def add(M, c, N):
    for i, row in enumerate(N):
        for j, v in enumerate(row):
            M[i][j] += c * v


def subdet(M, row, col):
    i, k = (j for j in range(3) if j != row)
    a, b = (j for j in range(3) if j != col)
    return M[i][a] * M[k][b] - M[k][a] * M[i][b]


def check(f):
    if f[0] <= 0 or any(c < 0 for c in f.coeffs()):
        raise ArithmeticError(str(f))


def verify(j, first, second, w1, w2):
    # Work in units of S, an integer polynomial of degree 4.
    c = 10 * q * (q - 2)
    S = c * p * (p - 2)
    err = p * (p - 2) * (q - 2)
    l = (10 * q - 8) * (q - 2) * w1
    g = 10 * q * r * w2
    L = p * (p - 2) * l
    D = p * (p - 2) * (g + l)
    T = l if j == 2 else zero
    mass = (p - 1) * (l + g) + T
    adjusted = [
        mass * ((p - 1) * (i == first) + int(i == second)) - (l + g - T) - p * T * int(i < 2)
        for i in range(4)
    ]
    rest = -(l + g - T)
    check(3 * S - rest)
    for d in adjusted:
        check(3 * S - d)
    # First form scaled by S*(r-2+j). Singles outside the active edge
    # have a prescribed sum and attain their minimum norm when equal.
    n = r - 2 + j
    u, v, w = [one, zero, zero], [zero, one, zero], [zero, zero, one]
    H = outer(
        [2 * p * S, S if j < 1 else zero, S if j < 2 else zero],
        [2 * p, one if j < 1 else zero, one if j < 2 else zero],
    )
    for i, z in enumerate([v, w]):
        if i < j:
            y = [a - b for a, b in zip(z, u)]
            add(H, n * (3 * S - adjusted[i]), outer(y, y))
        else:
            add(H, n * S, outer(z, z))
    add(H, 2 * n * (D - err), outer(u, u))
    add(H, -n * L, outer(v, w))
    add(H, -n * L, outer(w, v))

    # Sum of row differences, each row in units of S.
    rows = [[2 * d, zero, zero] for d in adjusted]
    if j >= 1:
        rows[0][2] = -L
    if j >= 2:
        rows[1][1] = -L
    rows.append([2 * rest, zero, zero])
    C = outer([zero] * 3, [zero] * 3)
    for i in range(4):
        for k in range(i + 1, 5):
            z = [a - b for a, b in zip(rows[i], rows[k])]
            add(C, p - 4 if k == 4 else one, outer(z, z))
    det = sum((-1) ** i * H[0][i] * subdet(H, 0, i) for i in range(3))
    for f in [H[0][0], subdet(H, 2, 2), det]:
        check(f)
    tr = sum((-1) ** (a + b) * C[a][b] * subdet(H, a, b) for a in range(3) for b in range(3))
    margin = 2 * (10 * p - 1) * mass * (p - 2) * det - 10 * n * tr
    # mass*p*(p-2) = S*((p-1)*D_actual+w_actual).
    check(margin)
    return margin


def main():
    count = 0
    for j in range(3):
        for w1, w2 in [(1, 0), (1, 1), (0, 1)]:
            if j and not w1:
                continue
            columns = [
                (d.degree(), int(d[0]))
                for i, k in permutations(range(4), 2)
                for d in [verify(j, i, k, w1, w2)]
            ]
            print(
                j,
                w1,
                w2,
                "max degree",
                max(d for d, _ in columns),
                "least constant",
                min(c for _, c in columns),
            )
            count += len(columns)
    print("All", count, "polynomial tests passed.")


if __name__ == "__main__":
    main()
