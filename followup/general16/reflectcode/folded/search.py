from math import comb, factorial, pi
import json
import numpy as np
from scipy.optimize import linprog


def restrict(m, a, b, ray=False):
    # matrix (k,i), power i to Bernstein coefficient k
    ps = []
    for j in range(m + 1):
        p = [comb(j, i) * a ** (j - i) * b**i for i in range(j + 1)]
        if not ray:
            p = np.convolve(p, [comb(m - j, i) for i in range(m - j + 1)])
        ps.append(list(p) + [0.0] * (m + 1 - len(p)))
    return np.asarray(ps, float).T


def zones(r, b, L, a=0):
    h = (2 - L) / L
    t = 8 / r
    v = 2 + 16 / r
    sn = b * (1 - (r - 8) / (r + 16) / h)
    A = 1 - t * (1 + h)
    U = t * h / b
    C = 1 - t * (t + v * h)
    V = t * v * h / b
    if a > 2 and h > 1 / (a - 1):
        switch = b * (1 - 1 / (a - 1) / h)
        yield 0, switch, 1 - t * a * h, t * a * h / b
        yield switch, sn, A, U
    else:
        yield 0, sn, A, U
    yield sn, b, C, V
    yield b, None, 1, 0


def coeffs(d, r, b, L, Ny, ns, alpha=0):
    n = 16 - r
    q = d + 1
    E = np.eye(q)
    F = np.array(
        [
            [
                (-1) ** i * comb(j + n // 2 - 1, j - i) / factorial(i) if i <= j else 0.0
                for j in range(q)
            ]
            for i in range(q)
        ]
    )
    Fpoly = np.kron(np.array([[1.0, 0, 1 / (2 * r)], [0.0, 1.0, 0.0], [0, 0, 1.0]]), F)
    at = Fpoly[0]

    def cuts(start, end, tail):
        if tail:
            end = 5 * d
        p = start
        while p < end - 1e-10:
            step = 1 / ns if p < 16 else (2 / ns if p < 32 else 4 / ns)
            x = min(end, p + step)
            yield p, x, False
            p = x
        if tail:
            yield end, 1, True

    rows = []
    for z in range(3):
        Fz = Fpoly[z * q : (z + 1) * q]
        for lo, hi, ray in cuts(0, None, True):
            rows.append(restrict(d, lo, hi, ray) @ Fz)
    # physical basis Y=-1+v*(1+a+c*s)
    for start, end, a, c in zones(r, b, L, alpha):
        m = d + 2 if c else d
        p = np.zeros((3, m + 1, 3, q))
        for i in range(3):
            for j in range(i + 1):
                for l in range(j + 1 if c else 1):
                    p[j, l : l + q, i, :] += (
                        comb(i, j) * (-1) ** (i - j) * comb(j, l) * (1 + a) ** (j - l) * c**l * E
                    )
        p = -p / np.array([factorial(i) for i in range(q)])
        p = p.reshape(3, m + 1, -1)
        nsub = Ny if end is None else max(2, Ny // 3)
        B = np.vstack(
            [restrict(2, i / nsub, (i + 1) / nsub)[:2] for i in range(nsub)]
            + [restrict(2, 0, 1)[-1:]]
        )
        for lo, hi, ray in cuts(start, end, end is None):
            W = restrict(m, lo, hi, ray) @ p
            W = (B @ W.reshape(3, -1)).reshape(-1, q * 3)
            rows.append(W)
    V = np.vstack(rows)
    return at, V


def solve(d, b, L, Ny, ns, scale=0.65, eps=1.0e-7, r=10, alpha=0):
    v, V = coeffs(d, r, b, L, Ny, ns, alpha)
    W = np.tile(scale ** np.arange(d + 1), 3)
    V *= W
    V /= np.max(np.abs(V), axis=1)[:, None]
    eq = np.tile(np.eye(d + 1)[0], 3)[None, :]
    import time

    tm = time.monotonic()
    # cutting planes
    idx = np.zeros(len(V), dtype=bool)
    idx[:: max(1, len(V) // 2000)] = True
    idx[-(2 * Ny + 1) * (d + 1) :] = True
    idx[: min(450, len(V))] = True
    for it in range(40):
        A = V[idx]
        rv = linprog(
            -v * W,
            -A,
            np.full(len(A), -eps),
            eq,
            [1],
            bounds=(None, None),
            options=dict(
                threads=1, primal_feasibility_tolerance=1.0e-10, dual_feasibility_tolerance=1.0e-10
            ),
        )
        if not rv.success:
            print(d, b, L, Ny, ns, scale, eps, rv.message[:50], flush=True)
            return 0, None
        z = V @ rv.x
        if np.min(z) > eps - 1.0e-9:
            break
        fres = np.where((z < eps - 1.0e-9) & ~idx)[0]
        if len(fres) == 0:
            break
        if len(fres) > 200:
            fres = fres[np.argsort(z[fres])[:200]]
        idx[fres] = True
    D = -rv.fun * 256 * (pi * (2 - L) / b) ** ((16 - r) // 2)
    print(
        r,
        d,
        b,
        L,
        Ny,
        ns,
        scale,
        eps,
        round(D, 10),
        round(z.min() / eps, 5),
        len(A),
        len(V),
        it,
        round(time.monotonic() - tm, 2),
        flush=True,
    )
    return D, rv.x * W


if __name__ == "__main__":
    for tag in [5, 15]:
        D, x = solve(13, 8, 1 + tag / 1000.0, 18, 5, 0.8, 4.0e-7, 10)
        if x is None:
            raise SystemExit("Failed to solve")
        u = np.rint(x * 10**12).astype("int64").reshape(3, -1).tolist()
        with open(f"trial{tag}.json", "w") as out:
            print(json.dumps(dict(zip("pqr", u)), indent=2), file=out)
