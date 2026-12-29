"""Numerical cross-check of the two analytic signs and transform conventions. No proof depends on it."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "solo16"))
from theta_check import *


def reg(t):
    if t < mp.mpf(".035"):
        return 0.0
    if t < 1:
        a, b, c = theta(1j / t)
        return float(mp.re(t**6 * a / (b * c) ** 2))
    a, b, c = theta(1j * t)
    q = mp.exp(-mp.pi * t)
    r = c / (a * b) ** 2
    if t > 1:
        r -= (q**-2 - 24 / q + 288) / 256
    return float(mp.re(r))


def K(n):
    s = np.asarray(n) * 0.5
    v = 2 * np.sin(pi * s) ** 2 * lap(reg, s)
    for k, A in [(0, 288 / 256), (1, -24 / 256), (2, 1.0 / 256)]:
        u = s - k
        v += 2 * pi * u * np.sinc(u) ** 2 * np.exp(-pi * u) * A
    return v


def C(n):
    return g(np.asarray(n) / 2) / (8 * pi) - K(n) / (24 * pi)


def B(t):
    if t < mp.mpf(".04"):
        return 0
    if t < mp.mpf(".5"):
        return float((2 * t) ** 6 * B(1 / (4 * t)))
    a, b, _ = theta(-mp.mpf(".5") + 1j * t)
    return float(mp.re(1j * a / abs(b) ** 4))


def D(n):
    s = np.asarray(n) / 2
    return (2 / pi) * f(2 * s) + (2 / (3 * pi)) * np.sin(pi * s) * lap(B, 2 * s)


if __name__ == "__main__":
    n = np.r_[
        0,
        0.01,
        0.25,
        0.5,
        1,
        1.5,
        2,
        2.5,
        3,
        3.5,
        3.99,
        4,
        4.01,
        4.5,
        5,
        5.5,
        6,
        6.5,
        7,
        8,
        9,
        10,
        11,
        12,
    ]
    c = C(n)
    d = D(n)
    # D(n)=C-hat(sqrt(n/2))/16, C(n)=D-hat(sqrt(n/2))/16
    ff = transform(C, np.sqrt(n / 2)) / 16
    gg = transform(D, np.sqrt(n / 2)) / 16
    print("Squared radius     C             D             C from D       D from C")
    for row in zip(n, c, d, gg, ff):
        print("%6.2f        % .6e % .6e % .6e % .6e" % row)
    print("Maximum errors", np.max(abs(gg - c)), np.max(abs(ff - d)))
    assert np.max(abs(gg - c)) < 1e-10 and np.max(abs(ff - d)) < 1e-10
    print("Signed samples", C(np.r_[3.0, 5.0, 7.0, 9.0, 11.0]))
    print(
        "6144 times slope near contact",
        (C(np.array([4.000001])) - C(np.array([3.999999]))) * 6144 / 2e-6,
    )
