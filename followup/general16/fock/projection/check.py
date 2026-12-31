"""Numerical tests for the balanced projection in one complex dimension.

Period one, a=m. Test points need not have separation two.
These double precision checks are separate from the proof.
"""

import numpy as np


def theta(m, x, z):
    # Evaluate in a centered exponential form, summing over each index class.
    w = x + z[:, None]
    F = np.empty((*w.shape, m), complex)
    for r in range(m):
        n = m * np.arange(-12, 13) + r
        logpre = (
            np.pi
            * m
            * (
                w * w / 2
                - np.abs(x) ** 2 / 2
                - z[:, None] * x.conjugate()
                - np.abs(z[:, None]) ** 2 / 2
            )
        )
        F[:, :, r] = np.exp(
            logpre[:, :, None] + (2j * np.pi * w[:, :, None] - np.pi * n / m) * n
        ).sum(2)
    return F


adj = lambda X: X.conj().swapaxes(-1, -2)


def balance(Y):
    n, m = Y.shape[1:]
    u = np.zeros(n)
    for i in range(24):
        Z = Y * np.exp(0.5 * u[None, :, None])
        Q = np.linalg.qr(Z, mode="reduced")[0]
        P = Q @ adj(Q)
        p = P.diagonal(axis1=1, axis2=2).real.mean(0)
        if max(abs(p - m / n)) < 5e-14:
            return u, Q, P
        h = np.diag(p) - np.mean(np.abs(P) ** 2, axis=0)
        delta = np.linalg.solve(h + 1 / n, m / n - p)
        u += delta * min(1.0, 2 / np.linalg.norm(delta))
    raise RuntimeError("Newton iteration did not converge")


def check(m, x, g):
    n = x.size
    t = np.arange(g) / g
    t = (t[:, None] + 1j * t).ravel()
    z = t / m
    W, Q, P = balance(theta(m, x, z))
    phase = np.exp(-2j * np.pi * np.imag(t.conj()[:, None] * x))
    H = phase[:, :, None] * P * phase[:, None, :].conj()
    b = np.fft.fft2(H.reshape(g, g, n, n), axes=(0, 1)) / g**2
    freq = np.fft.fftfreq(g, d=1 / g)
    k = 1j * freq[:, None] - freq
    r = k[:, :, None, None] + x[:, None] - x
    coef = np.abs(b) ** 2
    err = {}

    def test(name, a):
        err[name] = float(np.max(np.abs(a)))

    test("diagonal", b[0, 0].diagonal() - m / n)
    test("mass", coef.sum() / m - 1)
    for i in range(1, 5):
        test(f"power{i}", (coef * r**i).sum((0, 1, 3)))
    test("trace", np.pi * (coef * abs(r) ** 2).sum() - 1)
    j = 1
    rev = (-np.arange(g)) % g
    C = b[:, :, 0, :] * b[rev[:, None], rev, :, j] * b[0, 0, j, 0]
    v = x[j] - x[0]
    y = x - k[:, :, None] - x[0]
    test("closure", C.sum() - abs(b[0, 0, 0, j]) ** 2)
    test("area", (C.imag * (v.conjugate() * y).imag).sum() - 0.5 * abs(v * b[0, 0, 0, j]) ** 2)
    for a in range(1, 5):
        test(f"mixed{a}", (C * y**a).sum())
    # Compare averaged overlap and logarithmic determinant at translated samples.
    vals = []
    for h in [(0.012 + 0.008j) / m, (0.083 + 0.045j) / m, (0.43 + 0.28j) / m, (1.0 + 0.5j) / m]:
        Z = theta(m, x, z + h) * np.exp(0.5 * W[None, :, None])
        Q1 = np.linalg.qr(Z, mode="reduced")[0]
        A = adj(Q) @ Q1
        overlap = (np.abs(A) ** 2).sum() / (m * g * g)
        transform = (coef * np.cos(2 * np.pi * m * (h.conjugate() * r).imag)).sum() / m
        test(f"Fourier{len(vals)}", overlap - transform)
        delta = 2 * np.linalg.slogdet(A)[1].mean() / m + np.pi * m * abs(h) ** 2
        if not vals:
            test("near", delta)
        vals.append((overlap - np.exp(-np.pi * m * abs(h) ** 2), delta))
    print("level", m, "sites", n, "grid", g)
    print("largest error %.2e area error %.2e" % (max(err.values()), err["area"]))
    print("overlap gap and log gap")
    print(np.round(np.array(vals), 8))
    if max(err.values()) > 1e-8 or np.min(vals) < -1.0e-9:
        print(err)
        raise ValueError("check failed")


if __name__ == "__main__":
    check(1, np.array([0, 0.31 + 0.53j, 0.55 + 0.23j]), 80)
    check(2, np.array([0, 0.13 + 0.47j, 0.36 + 0.56j, 0.51 + 0.11j, 0.83 + 0.87j]), 80)
    check(
        3,
        np.array(
            [0, 0.12 + 0.53j, 0.35 + 0.16j, 0.4 + 0.7j, 0.73 + 0.84j, 0.77 + 0.28j, 0.12 + 0.92j]
        ),
        80,
    )
