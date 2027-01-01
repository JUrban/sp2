"""One more continuous cap inequality and tests on the 1/8 angle grid."""

import os, sys
import numpy as np
from scipy import sparse
import refit
from refit import cases

add_old = refit.caps


def extra(A):
    add_old(A)
    r = A.r
    L, M = cases(r)[4, 2, -1]
    x, y, z = L.T
    f = np.sign(y) * x
    c = np.where(
        (y == z) & (abs(y) == 4), ((f == 1) | (f == 4)).astype(float) + 0.5 * (f == 2), 0.0
    )
    I = 6 * M.sum(axis=0) - (A.N - 3) * c @ M
    A.block(
        ("seven",),
        0,
        sparse.csc_matrix(np.pad(I[None, :], ((0, 0), (r.m + r.kt, 0)))),
        0.0,
        1.0,
        0.04,
        weight=0.1,
    )


if __name__ == "__main__":
    refit.caps = extra
    refit.main()
