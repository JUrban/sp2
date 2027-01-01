"""Numerical exploration of five-shell trigonometric polynomials, unverified."""

import numpy as np
from scipy.optimize import minimize, linprog

H = np.array(
    [
        [i for i in range(16) if (f & i).bit_count() % 2 == k]
        for f in range(1, 16)
        for k in range(2)
    ]
)


def shells(x):
    # x is a batch in units of radians on integral coordinates
    c = 2 * np.cos(x)
    a = np.cos(x / 2)
    b = np.sin(x / 2)
    ca = c[..., H]
    o = ca[..., np.arange(30) ^ 1, :]
    u = a[..., H].prod(-1) * 128
    v = b[..., H].prod(-1) * 128
    E = u + v
    O = u - v
    e = ca.sum(-1)
    w = e * E - 8 * O
    z = e * O - 8 * E

    def elementary(t, k):
        # Newton
        d = [np.ones(t.shape[:-1])]
        for j in range(1, k + 1):
            d.append(
                sum(
                    (-1) ** (m - 1) * d[j - m] * (t**m).sum(-1) for m in range(1, j + 1)
                )
                / j
            )
        return d

    I = elementary(c, 4)
    B = elementary(o, 3)
    r = I[2] + E.sum(-1)
    s = (O * B[1]).sum(-1)
    t = (
        (c * c - 2).sum(-1)
        + I[4]
        + 32768 * (a.prod(-1) + b.prod(-1))
        + (E * B[2] + z).sum(-1)
    )
    h = (O * B[3] + w * B[1]).sum(-1)
    return np.stack((r, s, t, h), axis=-1)


def form(x):
    r, s, t, h = shells(x).T
    return np.stack(
        [1 + r / 32 + s / 512, -1 - r / 36 + t / 4320, h / 18432 - s / 512], axis=-1
    )


def scan(P, R, k=30):
    def f(x):
        return form(x) @ P

    vals = f(R)
    for i in np.argsort(vals)[:k]:

        def fg(x):
            z = np.array(x, np.complex128) + 1e-15j * np.eye(16)
            y = f(z)
            return y.real[0], y.imag / 1e-15

        res = minimize(
            fg,
            R[i],
            method="L-BFGS-B",
            jac=True,
            options=dict(ftol=1.0e-14, gtol=1.0e-11),
        )
        yield res.fun, res.x


if __name__ == "__main__":
    print(shells(np.zeros(16)), form(np.zeros(16)))
    rng = np.random.default_rng(16)
    R = np.vstack(
        [
            rng.random((2500, 16)) * np.pi * 4,
            rng.integers(0, 8, size=(2000, 16)) * np.pi / 4,
            rng.integers(0, 4, size=(2000, 16)) * np.pi / 2,
            rng.integers(0, 5, size=(2500, 16)) * np.pi * 2 / 5,
        ]
    )
    A = form(R)
    P = np.array([1.0, 25 / 32, 5 / 24])
    for step in range(25):
        M, X = zip(*list(scan(P, R, k=20)))
        Z = np.array(X)
        i = np.argmin(M)
        print(step, P, M[i], form(Z[i]), np.round(Z[i] / np.pi, 4), flush=True)
        if M[i] > -1.0e-9:
            break
        R = np.vstack([R, Z])
        A = np.vstack([A, form(Z)])
        z = linprog([0, 1.0], -A[:, 1:], A[:, 0], bounds=[(0, None), (None, None)])
        if not z.success:
            print(z.message)
            np.savez("failed.npz", R=R, A=A)
            break
        P = np.r_[1, z.x]
