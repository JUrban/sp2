"""Compare the closest pair to the Gaussian estimate in three plane examples."""

import numpy as np
from check import theta, balance


def sample(n, m, u, grid=30):
    rng = np.random.default_rng(u)
    x = rng.random(n) + 1j * rng.random(n)
    t = np.arange(grid) / grid
    t = (t[:, None] + 1j * t).ravel()
    z = t / m
    W, Q, P = balance(theta(m, x, z))
    phase = np.exp(-2j * np.pi * np.imag(t.conj()[:, None] * x))
    H = phase[:, :, None] * P * phase[:, None, :].conj()
    b = np.fft.fft2(H.reshape(grid, grid, n, n), axes=(0, 1)) / grid**2
    freq = np.fft.fftfreq(grid, d=1 / grid)
    k = 1j * freq[:, None] - freq
    r = abs(k[:, :, None, None] + x[:, None] - x)
    rad = np.pi * m * r * r
    w = (abs(b) / (m / n)) ** 2 * np.exp(np.minimum(50.0, rad))
    j = rad.ravel().argsort()[n]
    return rad.ravel()[j], w.ravel()[j], x


if __name__ == "__main__":
    for m, n, seed in [(1, 8, 524), (2, 8, 532), (1, 6, 500)]:
        for grid in [16, 80, 137]:
            s, r, x = sample(n, m, seed, grid)
            print(
                "level %d count %d seed %d grid %d squared argument %.10f ratio %.10f"
                % (m, n, seed, grid, s, r)
            )
            if r < 1.001:
                raise ValueError("missed excess")
