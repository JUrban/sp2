"""A non-product sample in two complex dimensions."""

import numpy as np
from check import theta, balance


def sections(m, x, z):
    a = theta(m, x[:, 0], z[:, 0])
    b = theta(m, x[:, 1], z[:, 1])
    return (a[:, :, :, None] * b[:, :, None, :]).reshape(len(z), len(x), m * m)


def run(m, x, g):
    t = np.arange(g) / g
    grid = lambda t: np.array(np.meshgrid(t, t, t, t, indexing="ij")).reshape(4, -1).T
    t = grid(t)
    z = (t[:, ::2] + 1j * t[:, 1::2]) / m
    n = len(x)
    w, Q, P = balance(sections(m, x, z))
    phase = np.exp(-2j * np.pi * m * np.imag(z.conj() @ x.T))
    H = phase[:, :, None] * P * phase[:, None, :].conj()
    b = np.fft.fftn(H.reshape(g, g, g, g, n, n), axes=(0, 1, 2, 3)).reshape(len(t), n, n) / len(t)
    del H, P
    freq = grid(np.fft.fftfreq(g, d=1 / g))
    k = 1j * freq[:, ::2] - freq[:, 1::2]
    amp = np.abs(b) ** 2
    er = 0.0

    def test(name, a):
        nonlocal er
        v = float(np.max(abs(a)))
        er = max(er, v)

    test("diagonal", b[0].diagonal() - m * m / n)
    test("mass", amp.sum() / m**2 - 1)
    f = np.arange(g)
    rev = np.arange(len(t)).reshape((g,) * 4)[np.ix_(*[(-f) % g] * 4)].ravel()
    cov = np.zeros((4, 4))
    for j in range(n):
        r = k[:, None, :] + x[j] - x
        a = amp[:, j, :]
        y = np.stack([r.real, r.imag], -1).reshape(-1, 4)
        cov += y.T @ (a.ravel()[:, None] * y)
        test("moments", (a * (r[:, :, 0] ** 2) * r[:, :, 1]).sum())
        if j == 0:
            continue
        C = b[:, 0, :] * b[rev, :, j] * b[0, j, 0]
        area = ((x[None, :, :] - x[0] - k[:, None, :]) @ (x[j] - x[0]).conjugate()).imag
        test("closure", C.sum() - abs(b[0, 0, j]) ** 2)
        test(
            "area",
            (C.imag * area).sum() - 0.5 * np.linalg.norm(x[j] - x[0]) ** 2 * abs(b[0, 0, j]) ** 2,
        )
    test("covariance", cov * (2 * np.pi / m) - np.eye(4))
    print("level", m, "sites", n, "complex dimension 2 grid", g, "max %.3g" % er, flush=True)
    return er


if __name__ == "__main__":
    rng = np.random.default_rng(128765)
    for m in [1, 2]:
        shape = (m * m + 5, 2)
        x = rng.random(shape) + 1j * rng.random(shape)
        er0 = run(m, x, 10)
        er1 = run(m, x, 16)
        er2 = run(m, x, 24) if m == 1 else er1
        if not (er1 < er0 and er2 <= er1 and er2 < 1.0e-6):
            raise ValueError("check failed")
