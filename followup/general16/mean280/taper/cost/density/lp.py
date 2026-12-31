import numpy as np
from scipy.optimize import linprog
import warnings

warnings.filterwarnings("ignore")


def constraints(t, d):
    p, q = np.ones_like(t), t
    y = [q]
    for n in range(1, d):
        p, q = q, ((2 * n + 14) * t * q - n * p) / (n + 14)
        y.append(q)
    return np.array(y)


def test(m, t, q):
    a = constraints(t, 30)
    z = linprog(
        -q.astype(float),
        -a,
        np.ones(a.shape[0]),
        np.ones((1, len(t))),
        [m - 1],
        options=dict(threads=1),
    )
    return -z.fun if z.success else np.nan


t = np.linspace(-1, 0.5, 7001)
for w in [0.1, 0.4, 0.7, 1.0, 1.15, 1.3, 1.6, 2.0, 2.2]:
    q = np.clip(1.0 - (4.0 - 8.0 * t) / w, 0.0, 1.0)
    print("ramp", w, *[round(test(m, t, q), 3) for m in [4320, 6000, 7000]])
for w in [0.2, 0.4, 0.7, 0.8, 0.85, 1.0]:
    print("step", w, *[round(test(m, t, t >= 0.5 - w / 8.0), 3) for m in [4320, 6000, 7000]])
