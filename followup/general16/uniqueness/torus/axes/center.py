"""Center-only reference with the same final physical and Fourier samples as joint."""

import numpy as np
from directions import lag, seq, scale
from pivot import Pivot


def reference(degree, d, k=2.0, m=0, a=4.0):
    top = 5 * degree + 68
    sig = (-1.0) ** np.arange(degree + 1)
    obj = (1 + m * np.exp(-4 * k) * lag(8 * k, degree)) * sig
    eq = (np.pi / k) ** 8 * np.ones(degree + 1) / 16
    bounds = [(-300, 300)] * (degree + 1)
    lp = Pivot(obj, eq, bounds)
    sq = max(top, (5 * d + 60) * a / k)
    mat = np.vstack(
        [
            -scale(lag(seq(0, sq, max(96, 5 * degree) * 16), degree)),
            scale(lag(seq(8 * k, top, max(64, 5 * degree) * 16), degree) * sig),
            -scale(lag(seq(0, sq, max(100, 5 * degree)), degree)),
        ]
    )
    fun, v = lp.minimize(mat)
    err = (mat @ v).max()
    print(
        "centers",
        degree,
        k,
        m,
        "obj %.7f resid %.3g max %.4f" % (fun, err, abs(v).max()),
        flush=True,
    )
    return fun


if __name__ == "__main__":
    for d, degree in ((9, 19), (11, 25), (15, 31)):
        for m in (0, 4320, 7000, 7800):
            reference(degree, d, 2.0, m)
