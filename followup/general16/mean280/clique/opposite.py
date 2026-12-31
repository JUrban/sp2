import numpy as np
from ordinary import P
import os


def level(m, k, degree=16):
    l1, l2, l3 = m.links[k : k + 3]
    S = m.size[k + 1]
    v = l1["v"]
    R = 2 + 2.0 / k
    n = 15 - k
    D = [(col, l1["r"]) for col in l1["D"]]
    T = {x: (col, S * l2["r"]) for x, col in zip(l2["v"], l2["D"])}
    U = {x: (col, S * m.size[k + 2] * l3["r"]) for x, col in zip(l3["v"], l3["D"])}
    assert set(T).issubset(v) and set(U).issubset(v)
    # additional point z touches endpoints x,y in a link. project off both
    rho = R - (R - 2) ** 2 / np.maximum(R - v / 4, 1e-10)
    for i, x in enumerate(v):
        assert x not in T or rho[i] >= -1.0e-9
        assert x not in U or rho[i] >= 1.0 - 1.0e-9
    # scale by expected number of common contacts, and allocate free quadrilaterals
    scale = np.clip(10.0 + 80.0 * (rho - 2) + 180.0 * np.maximum(0, rho - 2) ** 2, 1.0, S)
    scale[0] = S
    O = {}
    for i, x in enumerate(v):
        if x not in T:
            continue
        if x in U:
            O[i, 0] = O[0, i] = U[x]
        for j in range(1, i + 1):
            if v[j] in T and 4 * rho[i] >= v[j] - 1.0e-9:
                assert 4 * rho[j] >= x - 1.0e-9
                unit = l1["r"] * scale[i] * scale[j] / (len(v) ** 0.6)
                O[i, j] = O[j, i] = (m.var(1)[0], unit)
    for i, x in enumerate(v):
        if i == 0 or x not in T:
            continue
        a, ar = D[i]
        b, br = T[x]
        zz = [(v[j], *O[i, j]) for j in range(len(v)) if (i, j) in O]
        if zz:
            y, c, cr = map(np.asarray, zip(*zz))
        else:
            m.add(0, a, ar)
            m.add(0, b, -br)
            m.post(1)
            continue
        t = 1.0 - y / (2 * rho[i])
        p = P(t, degree, n)[:, 1:]
        m.add(np.arange(degree), b, br)
        m.add(np.arange(degree)[None, :], c[:, None], cr[:, None] * p)
        m.post(degree)
        r = scale[i]
        m.varpsd(0, 0, a, ar)
        m.varpsd(0, 1, b, br / r)
        m.varpsd(1, 1, b, br / r**2)
        m.varpsd(1, 1, c, cr / r**2)
        m.psd(2)
        vals = np.arange(1, int(os.getenv("INT", "6")) + 1)
        if len(vals):
            m.add(vals - 1, a, ar * vals * (vals + 1))
            m.add(vals - 1, b, -2 * vals * br)
            m.add(vals[:, None] - 1, c[None, :], cr[None, :])
            m.post(len(vals))
        # Nonpositive inner products / simplex bound
        cap = 0
        if abs(rho[i] - 2) < 1.0e-10:
            cap = 2 * n
        if rho[i] < 2 - 1.0e-10:
            cap = min(n + 1, int(np.floor(2 / (2 - rho[i]) + 1.0e-8)))
        if cap:
            m.add(0, b, br * (cap - 1))
            m.add(0, c, -cr)
            m.post(1)
        if abs(rho[i] - 2) < 1.0e-10 and all(y[(y > 4 + 1.0e-10)] >= 6.0 - 1.0e-10):
            # if z,z' not touching, their scalar product <= -1. thus at most two such z'.
            m.add(0, b, br * 2)
            m.add(0, c[y > 4], -cr[y > 4])
            m.post(1)
    return O
