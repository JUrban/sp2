"""Sampled LP with a hypothetical soft kissing inequality. Not rigorous."""

from kernel import C, np, Kernel
from scipy.optimize import linprog


def lag(n, d, s):
    A = [np.ones(len(s)), 1 - s / (n / 2)]
    for j in range(1, d):
        A.append(((2 * j + n / 2 - s) * A[-1] - j * A[-2]) / (j + n / 2))
    return np.stack(A, axis=-1)


from math import pi, factorial

V = pi**8 / factorial(8)
K = Kernel(22)


def lp(c, U, d=69, steps=14, alpha=4, margin=2e-8, ret=False):
    sig = (-1.0) ** np.arange(d + 1)
    t = alpha / (2 * pi)
    lim = d * 4 + 120
    x = np.arange(d * 5 + 1) / (5 * d)
    grid = np.r_[
        -lim * x**2,
        4 * alpha + (lim - 4 * alpha) * x,
        -np.geomspace(lim, 3200, 65),
        np.geomspace(lim, 3200, 65),
        alpha * np.r_[4.0:6.01:0.025],
    ]
    samples = np.linspace(0, 1, d * 80)
    dense = np.r_[-lim * samples**2, 4 * alpha + (lim - 4 * alpha) * samples]

    def mat(x):
        A = lag(16, d, abs(x))
        A[x <= 0] *= -sig
        sc = np.max(abs(A), axis=1)
        w = np.zeros(len(x))
        on = (x > 0) & (x <= 6 * alpha)
        s = x[on] / alpha
        f, g = K(np.maximum(s, 4)) if len(s) else (s, s)
        val = np.maximum(0, (c - C) * f + g) if c >= C else np.maximum(0, 1 - (s - 4) / c)
        w[on] = val * np.exp(x[on] / 2) / 4915.2
        return np.c_[A, -w] / sc[:, None], sc

    obj = 16 * t**8 * np.r_[np.ones(d + 1), U / C]
    D, _ = mat(dense)
    for it in range(steps):
        A, scale = mat(grid)
        ans = linprog(
            obj,
            A,
            -np.full(len(grid), margin),
            np.r_[sig, 0.0][None, :],
            [1.0],
            bounds=[(None, None)] * (d + 1) + [(0, None)],
            method="highs-ipm",
            options=dict(
                primal_feasibility_tolerance=1.0e-10,
                dual_feasibility_tolerance=1.0e-10,
                ipm_optimality_tolerance=1e-11,
            ),
        )
        if not ans.success:
            print(ans.message)
            return
        z = ans.x
        y = D @ z
        peaks = (
            np.nonzero((y[1:-1] >= y[2:]) & (y[1:-1] >= y[:-2]) & (y[1:-1] > -margin / 2))[0] + 1
        )
        if not len(peaks):
            break
        u = dense[peaks]
        h = dense[peaks + 1] - dense[peaks]
        for i in range(6):
            M = mat(np.concatenate([u - h, u, u + h]))[0]
            a, b, e = (M @ z).reshape(3, -1)
            u = u + h * np.clip(0.5 * (e - a) / np.maximum(1e-15, 2 * b - a - e), -0.95, 0.95)
            u = np.where(u > 0, np.maximum(u, 4 * alpha), u)
            h *= 0.275
        grid = np.r_[grid, u]
    print(
        "cost",
        round(c, 2),
        "U",
        U,
        "d",
        d,
        "a",
        alpha,
        "ratio %.8f upper %.9f raw %.5f slope %.4f gap %.3g"
        % (
            ans.fun,
            ans.fun * V / 16,
            ans.fun - U * 16 * t**8 * z[-1] / C,
            16 * t**8 * z[-1],
            max(y),
        ),
        it,
        flush=True,
    )
    if ret:
        return dict(z=z, grid=grid, c=c, U=U, ans=ans.fun)


if __name__ == "__main__":
    for c in (C, 5300, 5500, 5700, 5900):
        for u in (6999, 7100, 7200, 7250, 7300, 4320):
            lp(c, u, d=83)
