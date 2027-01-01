"""Internal checks for the numerical mode search. No theorem relies on floats."""

from math import comb
from fractions import Fraction as Q
import numpy as np
from turn import norm, step
from scan import run
from circle import kernels
from zonal import kernels as previous


def original(p, q):
    a = Q(12 + 2 * q, 12 + q)
    for j in range(q):
        a *= Q(13 + j, p + 13 + j)
    yield a
    for i in range(1, p - q + 1):
        a *= Q((p - q + 1 - i) * (q + 6 + i), i * (p + 7 - i))
        yield a


def verify():
    for x in range(41):
        for y in range(x + 1):
            t = norm(x, y)
            if 0 < y < x:
                assert t == tuple(r[-1] for r in step(x, y, 1)[-1])
            assert t == tuple(original(x, y))
    print("Rational diagonal recurrences agree through first part 40")
    rng = np.random.default_rng(411)
    V = np.linalg.qr(rng.normal(size=(206, 16, 2)))[0]
    X = V[:, :2].reshape(-1, 4).T
    X = np.c_[X, [1, 0, 0, 1], [0.5, 0, 0, 1], [0.6, 0.8, -0.8, 0.6], [0.6, 0.4, -0.8, 0.3]]
    degree = 13
    modes = 0
    for (p, q, U), (a, b, V), (s, t, K) in zip(
        kernels(X, degree), run(X, degree), previous(X, str(degree)), strict=True
    ):
        assert (p, q) == (a, b) == (s, t)
        assert np.max(abs(U - V)) < 1e-10
        assert np.max(abs(np.einsum("iab,jab->ij", U, U) - np.einsum("iab,jab->ij", K, K))) < 1e-9
        # Compare spectra after using the kernels as blocks with a common unknown
        # orthogonal change of basis at every label.
        weights = rng.normal(size=(len(X[0]), 3, 3))

        def eig(Y):
            L = np.einsum("iab,ijk->ajbk", Y, weights).reshape(3 * Y.shape[1], -1)
            return np.linalg.eigvalsh(0.5 * (L + L.T))

        assert np.max(abs(eig(K) - eig(V))) < 1e-9
        modes += 1
    print(
        modes,
        "unordered modes agree with the Casimir descent to degree",
        degree,
        "on",
        X.shape[1],
        "frames",
    )
    count = 0
    for p, q, K in run(X[:, :32], 42):
        assert np.max(np.linalg.norm(K, ord=2, axis=(1, 2))) < 1.00001
        count += 1
    print(count, "norm smoke tests through degree 42")


if __name__ == "__main__":
    verify()
