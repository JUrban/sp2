"""Independent check of cyclic angular recurrences via the normal polynomial method.

Here V = xi*eta - m*m from cyclic.pdf is a multiple of D, so m V^b is a cyclic
symbol. These tests are checks on the calculation, not part of the proof.
"""

from functools import lru_cache
from math import comb, factorial, prod
import sympy as sp

if not __debug__:
    raise RuntimeError("Run without -O")


def step(A):
    # Apply the mixed Laplacian to m^a V^b.
    R = {}
    for (a, b), c in A.items():
        if a:
            R[a - 1, b] = R.get((a - 1, b), 0) + c * a * (15 + a + 4 * b)
        if b:
            R[a + 1, b - 1] = R.get((a + 1, b - 1), 0) - c * 2 * b * (2 * b + 13)
    return R


@lru_cache(None)
def entry(a, b, n, j):
    # Normal-ordered scalar from m^a V^b, binomial expansion.
    return sum(
        comb(b, k)
        * (-1) ** (b - k)
        * prod(4 * (n - i) * (n + j + 7 - i) for i in range(k))
        * prod(2 * (n - k) + j - i for i in range(a + 2 * (b - k)))
        for k in range(b + 1)
    )


Q = sp.QQ.algebraic_field(sp.sqrt(3))
q = Q.from_sympy(2 - sp.sqrt(3))
h = Q.from_sympy(1 / sp.sqrt(3) - sp.Rational(1, 2))


def eigenvalues(b, N):
    A = {(1, b): 1}
    out = {(n, j): Q.zero for j in range(3) for n in range(N + 1 - j)}
    i = 0
    while A:
        for n, j in out:
            v = sum(c * entry(u, k, n, j) for (u, k), c in A.items())
            out[n, j] += ((-h) ** i) * Q.convert(sp.Rational(v, factorial(i)))
        i += 1
        A = step(A)
    return {(n, j): v * q ** (2 * n + j) for (n, j), v in out.items()}


def check(b, N=21):
    L = eigenvalues(b, N)
    M = {-1: Q.zero}
    for n in range(N + 1):
        M[n] = (M[n - 1] * n - L[n, 0]) / Q.convert(n + 8)
    for n in range(N):
        assert L[n, 1] * 4 == M[n - 1] * n - M[n] - M[n + 1] * (n + 9)
    for n in range(N - 1):
        assert L[n, 2] * 15 == M[n - 1] * n + M[n] * 5 + M[n + 1] * 5 - M[n + 2] * (n + 10)


if __name__ == "__main__":
    for b in range(9):
        check(b)
    print(
        "Both angular recurrences agree on 9 basis elements through degree 17, 369 exact comparisons."
    )
