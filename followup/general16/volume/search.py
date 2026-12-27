"""Optional sampled search for the radial multiplier. Acceptance is by check.py."""

import json
from pathlib import Path
import numpy as np
from scipy.special import comb, eval_genlaguerre
from scipy.optimize import linprog

root = Path(__file__).resolve().parents[2] / "solo16" / "universal"
claim = json.load(open(root / "weighted9/claim.json"))
z = np.array(claim["z"], float) * (-1.0) ** np.arange(len(claim["z"]))
roots = np.array(
    [
        21.8273498924,
        32.895394,
        40.4587138245,
        53.3737857979,
        66.9892426678,
        80.8920029194,
        95.3329080387,
        110.513087418,
        124.837971972,
        139.833288224,
        154.317409909,
        169.554512024,
        185.15488136,
        201.228594992,
        218.72356464,
        238.398016986,
        261.621230106,
        290.20198306,
    ]
)


def B(d, t):
    j = np.arange(d + 1)
    return eval_genlaguerre(j[None, :], 7, t[:, None]) / comb(j + 7, 7) * np.exp(-0.5 * t)[:, None]


from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks


def refine(r=3, d=37, w=0.000002):
    k = 0.5
    # k denotes the ratio of Fourier arguments
    H = (-1.0) ** np.arange(d + 1)

    def peak(t):
        return np.sqrt(B(len(z) - 1, t) @ z / z.sum())

    def basis(t):
        return B(d, k * t)

    def G(u):
        return B(d, u) * H

    def m(u):
        return np.max(abs(G(u)), axis=-1)

    def floor(u):
        return np.maximum(2e-9, w * np.minimum((40 / u) ** 5.0, 1))

    def maxes(t, M):
        v = M(t)
        mm = find_peaks(v)[0]
        a = np.zeros(len(mm))
        for j, i in enumerate(mm):
            a[j] = minimize_scalar(
                lambda t: -M(np.array([t]))[0],
                method="bounded",
                bounds=(t[i - 1], t[i + 1]),
                options={"xatol": 1.0e-9},
            ).x
        return a, M(a)

    T = np.unique(
        np.r_[np.arange(0.05, 360, 0.45), roots, np.arange(350, 541, 3), [580, 650, 750, 920, 1100]]
    )
    U = np.unique(
        np.r_[
            np.arange(4 * r / k, 4 * d + 30, 0.5),
            np.arange(4 * d + 30, 8 * d + 100, 1.0),
            12 * d + 100,
            1000,
        ]
    )
    ttest = np.unique(np.r_[np.arange(0.001, 400, 0.12), roots, np.arange(400, 930, 0.5)])
    utest = np.arange(4 * r / k, 300, 0.04)
    Ct = peak(ttest)
    Ut = m(utest)
    for it in range(24):
        q = peak(T)
        Phi = basis(T)
        Gl = G(U)
        A = np.r_[
            np.c_[Phi, q * np.minimum(T, 1)],
            np.c_[-Phi, q * np.minimum(T, 1)],
            np.c_[Gl, np.zeros(len(U))],
        ]
        b = np.r_[q, q, -m(U) * floor(U)]
        c = -np.r_[np.zeros(d + 1), 1.0]
        Aeq = np.array([np.r_[np.ones(d + 1), 0.0]])
        beq = np.ones(1)
        scale = np.maximum(np.max(abs(A), axis=1), np.abs(b) * 0.00001)
        sol = linprog(
            c,
            A / scale[:, None],
            b / scale,
            Aeq,
            beq,
            bounds=(None, None),
            options=dict(primal_feasibility_tolerance=1.0e-10, dual_feasibility_tolerance=1.0e-10),
        )
        if not sol.success:
            print(sol.message, flush=True)
            return
        x = sol.x[:-1]
        tscore = lambda t: (
            (abs(basis(t) @ x) / (Ct if t is ttest else peak(t)) - 1) / np.minimum(t, 1)
        )
        uscore = lambda u: (G(u) @ x) / (Ut if u is utest else m(u)) / floor(u)
        tt, ts = maxes(ttest, tscore)
        uu, us = maxes(utest, uscore)
        tf = np.r_[ttest[0], tt, ttest[-1]]
        uf = np.r_[utest[0], uu, utest[-1]]
        print(r, d, w, it, -sol.fun, max(tscore(tf)), max(uscore(uf)), flush=True)
        if sol.fun > 0:
            return
        if max(tscore(tf)) < -0.00001 and max(uscore(uf)) < -0.1:
            break
        T = np.unique(np.r_[T, tt[ts > sol.fun * 0.99]])
        U = np.unique(np.r_[U, uu[us > -0.95]])
    return x


if __name__ == "__main__":
    solution = refine()
    result = [round(float(s) * 10**8) for s in solution]
    print(result)
    print("Match:", result == json.loads(Path(__file__).with_name("radius3.json").read_text()))
