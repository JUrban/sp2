from pairs import *


def tryit(B=(1, 2, 4, 128), n=20):
    S = span(B)[1:]
    A = frame_sets()
    U = np.array([A[s] for s in S if not q(s)], dtype=float)
    V = np.vstack([A[s] for s in S if q(s)]).astype(float)
    rr = [s for s in S if not q(s)]
    G = np.array([[q(x ^ y) for x in rr] for y in rr]).astype(float)
    U = U.reshape(-1, 16).copy()
    print("shape", U.shape, V.shape, G.sum())

    def evaluate(y):
        f = U @ y
        g = V @ y
        r = np.cos(f).reshape(-1, 32).mean(1)
        z = np.cos(g).sum() / 512
        a = 1 + r.sum() + z
        b = 2 * z - r @ (G @ r) / 3
        ra = -np.einsum("ijk,ij->ik", U.reshape(-1, 32, 16), np.sin(f).reshape(-1, 32)) / 32
        za = -(np.sin(g) @ V) / 512
        u = ra.sum(0) + za
        v = 2 * za - 2 / 3 * (G @ r) @ ra
        return a, b, u, v

    rng = np.random.default_rng(116)
    lo, hi = 0, 1
    for alpha in [0, 0.5, 1, 0.25, 0.125, 0.375, 0.0625]:

        def fun(y):
            a, b, u, v = evaluate(y)
            return a + alpha * b, u + alpha * v

        out = []
        for z in range(n):
            r = minimize(fun, rng.random(16) * np.pi * 2, jac=True, method="BFGS", tol=1e-8)
            out.append(r.fun)
            a, b = evaluate(r.x)[:2]
            if b > 1e-7:
                lo = max(lo, -a / b)
            elif b < -1e-7:
                hi = min(hi, -a / b)
        print(alpha, Counter(np.round(out, 6)), lo, hi, flush=True)


if __name__ == "__main__":
    tryit()
