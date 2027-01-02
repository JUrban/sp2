"""Independent check of the spectral table and formal constants in modes.tex.

Requires Python 3, SymPy.  Coordinates of the shell below are doubled.
"""

from collections import Counter
from itertools import combinations, product
import sympy as s
from sympy.matrices.normalforms import hermite_normal_form


def polynomials():
    t, c, d = s.symbols("t c d")
    a = s.sqrt(145)
    n = (7 + a) / 2
    beta = 1 / (4 * n)
    H = (145 + 9 * a) / 16
    J = (23 + 31 * a) / 2304
    K = (629 + 109 * a) / 1152
    P = (923 + 67 * a) / 1152 * t * t - (20 + a) / 12 * t - 2
    Q = P + (t - n) ** 2 / 8
    U = t - c
    B = t * t - U
    f = (
        B**2 / 8
        + 2 * beta * t * t * B
        - 2 * B
        - (1 + 8 * beta) * U * B
        - 8 * beta**2 * t * t * (16 * (t - d) - 2 * U + t * t)
    )
    g = (
        H * t * (t - n)
        + t * (t - n) ** 2 * (J * t + K)
        + P * c
        + (20 + a) / 24 * c * c
        + 128 * beta**2 * t * t * d
    )
    assert s.simplify(f - g) == 0
    for A in [
        Q,
        (K - s.Rational(1, 8)) * (t - n) ** 2
        + 128 * beta**2 * t * t
        - Q / 14
        - s.Rational(1, 5),
    ]:
        z = s.Poly(A, t, extension=a)
        assert s.simplify(z.LC()) > 0 and s.simplify(z.discriminant()) < 0
    R = 1 - 136 * t**2 / 45 + 10 * t**4 / 9 - 4 * t**6 / 45
    assert all(R.subs(t, i) == (-1) ** i for i in range(4))
    x = 2160 * sum(
        R.coeff(t, 2 * j) * m for j, m in enumerate([1, c / 8, c * c / 24, c**3 / 48])
    )
    assert s.expand(x + 4 * (c - 10) * (c - 9) * (c - 6)) == 0
    print(
        "Both quadratic tests positive; combined polynomial and shell interpolation agree."
    )


def planes():
    for mask in range(1, 16):
        for bit in (0, 1):
            yield [i for i in range(16) if (mask & i).bit_count() % 2 == bit]


def shell():
    for i, j in combinations(range(16), 2):
        for a, b in product([-2, 2], repeat=2):
            x = [0] * 16
            x[i], x[j] = a, b
            yield x
    for H in planes():
        for signs in product([-1, 1], repeat=8):
            if sum(signs) % 4:
                continue
            x = [0] * 16
            for i, a in zip(H, signs):
                x[i] = a
            yield x


def spectrum():
    I = s.eye(16)
    generators = [4 * I[:, 0], s.ones(16, 1)] + [
        2 * (I[:, 0] + I[:, i]) for i in range(1, 16)
    ]
    generators += [s.Matrix([int(i in H) for i in range(16)]) for H in planes()]
    L = hermite_normal_form(s.Matrix.hstack(*generators))
    assert L.det() == 2**12
    V = list(shell())
    assert len(V) == 4320
    A = L.inv() * s.Matrix(V).T
    assert all(v.is_Integer for v in A)
    labels = Counter(
        sum((int(v) % 2) << j for j, v in enumerate(col)) for col in A.T.tolist()
    )
    assert set(labels.values()) == {2} and len(labels) == 2160 and 0 not in labels
    T = [int(i in labels) for i in range(1 << 16)]
    for j in range(16):
        for i in range(1 << 16):
            if (i >> j) & 1:
                continue
            k = i ^ (1 << j)
            T[i], T[k] = T[i] + T[k], T[i] - T[k]
    assert Counter(T) == {2160: 1, 112: 135, -144: 120, 240: 2160, 0: 30720, -16: 32400}
    print("Conflict eigenvalues on G/2G", sorted(Counter(T).items()))
    # Evaluate at y+x/2 in the last paragraph.
    y = [-1] + [1] * 7 + [2] + [0] * 7
    x = [0] * 14 + [2, 2]
    h = [2 * a + b for a, b in zip(y, x)]  # four times the test vector
    residues = Counter(sum(a * b for a, b in zip(h, v)) % 8 for v in V)
    assert all(residues[j] == residues[-j % 8] for j in range(8))
    assert residues[1] == residues[3] and residues[0] - residues[4] == -128
    print("Last example, phase residues mod 8", sorted(residues.items()), "W = -3")


if __name__ == "__main__":
    polynomials()
    spectrum()
