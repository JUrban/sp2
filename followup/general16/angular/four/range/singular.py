"""Semidefinite version of the verifier. All arithmetic is integral."""

from fractions import Fraction as Q
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mobius import build, initial
from squares import verify
from integral import schur
from framecheck import frames, small


def bareiss(A):
    r = len(A)
    assert all(A[i][j] == A[j][i] for i in range(r) for j in range(i))
    z = 1
    nullity = 0
    for i in range(r):
        p = A[i][i]
        assert p >= 0, (i, p)
        if p == 0:
            assert all(A[j][i] == 0 for j in range(i + 1, r))
            nullity += 1
            continue
        for j in range(i + 1, r):
            for k in range(i + 1, j + 1):
                A[j][k], a = divmod(p * A[j][k] - A[j][i] * A[k][i], z)
                assert a == 0
        z = p
    return nullity


def upper_failure(A):
    """Conservative upper Schur chain, only to reject bad numerical trials."""
    n = len(A)
    for i in range(n):
        d = A[i][i]
        if d <= 0:
            return d < 0
        for k in range(i + 1, n):
            x = A[k][i]
            for j in range(i + 1, k + 1):
                A[k][j] += (-x * A[j][i]) // d
            A[k][k] += n - i - 1
    return False


def check(L, show=False):
    L.norm <<= 120
    L.Y = {k: v << 120 for k, v in L.Y.items()}

    def test(name, A):
        if L.N.denominator != 1:
            h = L.N.denominator**2
            A = [[x * h for x in row] for row in A]
            assert all(x.denominator == 1 for row in A for x in row)
            A = [[x.numerator for x in row] for row in A]
        try:
            return schur([row[:] for row in A])
        except AssertionError:
            if len(A) > 60 and upper_failure([row[:] for row in A]):
                raise AssertionError(("negative Schur pivot in upper bound", name))
            try:
                nul = bareiss(A)
            except AssertionError:
                print("failure", name, flush=True)
                raise
            if show or name[0] != "global":
                print("nullity", name, nul, "of", len(A), flush=True)
            return 0

    L.test = test
    small(L, strict=False)
    for n in (2, 3, 4):
        verify(L, n)
    frames(L)


if __name__ == "__main__":
    for d in (8, 10):
        N, H = initial(d)
        print(d, N, "correction", H[-1], flush=True)
        assert N in (Q(60384, 7), Q(8364))
        L = build(N, H)
        check(L)
        print("PASS", d, N, flush=True)
