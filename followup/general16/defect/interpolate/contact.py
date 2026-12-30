"""Numerical check of the first derivative and its inverse Fourier transform."""

from sample import L, Pair, mp, mesh, np, pi, hankel, weight

# At small heights computing (psi-J/6)/h directly loses many digits.
mp.dps = 295


class Derivative(Pair):
    def __init__(self, k=50):
        # T_1 Xi at H=0. Remove the exponential and the constant terms for quadrature.
        self.remainder = [(1, mp.mpf(1) / 16, -(L + mp.mpf(5) / 3) / 16), (0, 0, mp.mpf(9) / 2)]
        # k_H=4/pi * integral/sine transform of Xi/(H+2), with factor 4 in G.
        self.D = mp.mpf(8192) / mp.pi
        self.gy, w = mesh(
            [0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 18.0, 26.0], k
        )
        self.gw = w * np.array([float(self.reg_g(mp.mpf(y))) for y in self.gy])

    def reg_g(self, y):
        if y < mp.mpf(".038"):
            return 0
        h, j, psi = weight(y)
        r = psi - 2 * (psi - j / 6) / h
        if y > 2:
            r -= sum((a * mp.pi * y + b) * mp.exp(mp.pi * k * y) for k, a, b in self.remainder)
        return self.D * r


if __name__ == "__main__":
    p = Derivative()
    vals = p.g(np.linspace(0, 20, 10001))
    print("sampled min", f"{min(vals):.3g}")
    assert min(vals) > -1e-12
    s = np.array([0, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19], dtype=float)
    a = hankel(p.g, s, 45)
    for k, v in zip(s, a):
        print(f"sq {k:2.0f} contact functional {v:.10g}")
        if k == 0:
            assert abs(v - 4320) < 2e-8
        if k == 2:
            assert abs(v - 120) < 1e-10
        if k == 4:
            assert abs(v + 1) < 1e-10
        if k > 4:
            if k % 2 == 0:
                assert abs(v) < 1e-11
            else:
                assert v * np.sin(pi * k / 2) < 0
    p0 = Pair(".15", 41)
    for t in (".45", ".38", ".32", ".28", ".25"):
        w = Pair(t, 41)
        grid = np.linspace(0, 6, 1001)

        est = (p0.g(grid) / float(p0.mass) - w.g(grid) / float(w.mass)) * 16 * 8192 / float(w.h)
        print(
            "finite difference",
            t,
            "relative error",
            f"{max(abs(est - p.g(grid))) / max(p.g(grid)):.3g}",
        )
