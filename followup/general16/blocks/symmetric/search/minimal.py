from fours import *


def primal(m, strict):
    q, s, A, M = make(m)
    I = s >= 4
    R = A / M
    n = s.size
    for z, k in enumerate([0.0001, 0.0, 0.00001]):
        obj = np.ones(len(q))
        if strict:
            obj[s % 1 != 0] += k
        rv = linprog(
            -obj[I],
            -R[I, 1:].T,
            np.ones(n - 1),
            bounds=(0, None),
            method="highs-ds",
            options={"dual_feasibility_tolerance": 1.0e-8, "primal_feasibility_tolerance": 1.0e-8},
        )
        if not rv.success:
            continue
        print(m, k, 1 - rv.fun, flush=True)
        if -rv.fun >= 4095.999:
            continue
        np.save("dual2356.npy", -rv.ineqlin.marginals)
        y = -rv.ineqlin.marginals
        T = R[I, 1:]
        V = A
        mask = I
        target = 4096
        want = I & (s % 1 != 0) if strict and k > 0 else np.zeros(n, bool)
        gap = 0.001

        def exact():
            ok = np.r_[True, y > gap * 0.001]
            close = 1 + T @ y > -gap * 0.001
            assert not np.any(want[mask][close])
            B = np.vstack([V[0].copy(), V[mask][close]])[:, ok]
            B[0, 0] -= target * M[0]
            print("rref", len(q), B.shape, flush=True)
            U = fmpz_mat(B[:, ::-1].tolist())
            W, den, k = U.rref()
            rows = W.tolist()[:k]
            I = [next(i for i, t in enumerate(row) if t != 0) for row in rows]
            assert all(row[i] == den for row, i in zip(rows, I))
            ix = np.where(ok)[0][::-1].tolist()
            x = np.r_[1 / M[0], y / M[1:]]
            for pw in (16, 22, 28, 34, 40, 52):
                vals = [round((2**pw) * x[i]) for i in ix]
                g = [a * int(den) for a in vals]
                for j, i in enumerate(I):
                    g[i] = int(g[i] - sum(a * b for a, b in zip(rows[j], vals)))
                if den < 0:
                    g = [-v for v in g]
                if min(g) < 0:
                    continue
                f = [0] * len(q)
                for i, b in zip(ix, g):
                    f[i] = b
                h = math.gcd(*f)
                if not h:
                    continue
                f = [i // h for i in f]
                r = V.astype(object) @ f
                if not (
                    f[0] > 0
                    and r[0] == target * int(M[0]) * f[0]
                    and max(r[mask]) <= 0
                    and max(r[want], default=-1) < 0
                ):
                    continue
                return f

        if 1 - rv.fun < 4096.999:
            w = np.r_[1 - 1.0e-8, y / M[1:]]
            B = np.rint(w * 1.0e15).astype(np.int64).astype(object)
            H = A.astype(object) @ B
            print("approx", H[0] / B[0], max(H[I]) / B[0], flush=True)
            if max(H[I]) <= 0 and H[0] < 4097 * B[0] and min(B) >= 0:
                Path("approx.json").write_text(json.dumps([m, 4097, list(map(int, B))]))
        if 1 - rv.fun > 4096.00001:
            continue
        ans = exact()
        if ans:
            Path("exact.json").write_text(json.dumps([m, target, ans]))
            return


if __name__ == "__main__":
    primal((2, 3, 5, 6), True)
