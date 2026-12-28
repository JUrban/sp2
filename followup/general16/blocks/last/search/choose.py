from itertools import combinations


def bits(i):
    return [(i >> j) & 1 for j in range(6)]


def cost(i):
    a, b, c, p, q, r = bits(i)
    return (a or p, b or q, 2 * c if c else r)


def good(i):
    return sum(cost(i)) % 2 == 0


def subspaces():
    G = [i for i in range(1, 64) if good(i)]
    for x, y in combinations(G, 2):
        if x ^ y < y or not good(x ^ y):
            continue
        T = [0, x, y, x ^ y]
        V = [i for i in G if i == min(i ^ j for j in T) and all(good(i ^ j) for j in T)]
        assert len(V) == 2
        yield T, V


from find import *
from itertools import product

q, s, A, M = make([4, 4, 8])
q = np.array(q)
R = A / M
d = np.array([4, 4, 8])


def valid(H):
    ok = np.zeros(len(q), bool)
    b = q > d
    for i in H:
        h = bits(i)
        l = np.array(h[:3])
        p = np.array(h[3:])
        ok |= (b == l).all(1) & ((q % 2 == p) | b).all(1)
    return ok & (s >= 4)


from fractions import Fraction


def get2(pairs, target, gap=0.005):
    m = (4, 4, 8)
    Q, s, A, M = make(m)
    X = A[pairs, 1:]
    L, n = X.shape
    T = X / M[None, 1:]
    d = np.r_[np.zeros(n), np.ones(n + L)]
    eq = d.copy()
    eq[:n] = 1
    eq[n:] = 0
    C = sparse.hstack([sparse.vstack([-sparse.eye(n), sparse.csr_matrix(T)]), sparse.eye(n + L)])
    v = linprog(
        -d,
        A_ub=C,
        b_ub=np.r_[np.zeros(n), -np.ones(L)],
        A_eq=eq[None, :],
        b_eq=[target - 1],
        bounds=[(0, None)] * n + [(0, gap)] * (n + L),
        options={"primal_feasibility_tolerance": 1.0e-9, "dual_feasibility_tolerance": 1.0e-9},
    )
    if not v.success:
        return print(m, v.message)
    z = v.x[:n]
    x = np.r_[1.0, z / M[1:]]
    ok = np.r_[True, z > gap * 0.01]
    J = 1 + T @ z > -gap * 0.01
    B = np.vstack([A[0].copy(), A[pairs][J]])[:, ok]
    B[0, 0] -= target
    H = fmpz_mat(B[:, ::-1].tolist())
    Y, den, rank = H.rref()
    y = Y.tolist()[:rank]
    I = [next(i for i, t in enumerate(row) if t != 0) for row in y]
    assert all(y[j][i] == den for j, i in enumerate(I))
    ix = np.where(ok)[0][::-1].tolist()
    for width in (256, 1024, target, 2**16, 2**20, 2**28, 2**40):
        vals = [round(width * x[j]) for j in ix]
        g = [a * int(den) for a in vals]
        for i, t in zip(I, y):
            g[i] = int(g[i] - sum(a * b for a, b in zip(t, vals)))
        b = [0] * len(Q)
        for i, T0 in zip(ix, g):
            b[i] = int(T0)
        c = math.gcd(*b) * (1 if b[0] > 0 else -1)
        b = [k // c for k in b]
        f = A.astype(object) @ np.array(b, dtype=object)
        if (
            min(b) >= 0
            and f[0] == target * b[0]
            and max(f[pairs]) <= 0
            and (target == 2048 or max(f[pairs & (s % 2 == 1)], default=-1) < 0)
        ):
            print(
                m,
                n,
                sum(ok),
                sum(J),
                "rank",
                rank,
                "round",
                width,
                "diag",
                b[0],
                "max",
                max(b),
                "free",
                sum(f[pairs] < 0),
                "total",
                sum(a > 0 for a in b),
                flush=True,
            )
            return b
    print(
        "Failed", m, "min", min(b), "sum", f[0] - target * b[0], "worst", max(f[pairs]), flush=True
    )


def fit(ok, target):
    T = R[ok, 1:]
    U = 1 + 0.01 * (s[ok] % 2)
    if target == 2048:
        U *= 0
        U += 1
    z = linprog(
        np.ones(len(q) - 1),
        T,
        -U,
        bounds=(0, None),
        options=dict(primal_feasibility_tolerance=1.0e-9, dual_feasibility_tolerance=1.0e-9),
    )
    if z.fun + 1 > target + 1.0e-6:
        return None
    w = np.r_[1, z.x] / M
    for den in (500, 5000, 100000, 10000000):
        f = [Fraction(float(x)).limit_denominator(den) for x in w]
        g = math.lcm(*(x.denominator for x in f))
        B = np.array([int(x * g) for x in f], object)
        X = A.astype(object) @ B
        if (
            X[0] <= target * B[0]
            and max(X[ok]) <= 0
            and (target == 2048 or max(X[ok & (s % 2 == 1)], default=-1) < 0)
        ):
            return B.tolist()
    return (
        get2(ok, target)
        or get2(ok, target, 0.00001)
        or (_ for _ in ()).throw(ValueError([target, z.fun, sum(w > 0)]))
    )


def pick():
    cases = []
    for T, V in subspaces():
        H = [i ^ j for i in [0, *V, V[0] ^ V[1]] for j in T]
        cases.append((T, valid(T), valid(H)))
    tests = []
    assignment = []
    for T, vt, vh in cases:
        for i, (target, B) in enumerate(tests):
            val = A.astype(object) @ B
            if target == 2048:
                if max(val[vt]) <= 0:
                    break
            elif max(val[vh]) <= 0 and max(val[vh & (s % 2 == 1)], default=-1) < 0:
                break
        else:
            i = len(tests)
            B = fit(vh, 4096)
            if B:
                tests.append([4096, B])
            else:
                tests.append([2048, fit(vt, 2048)])
            print(
                i,
                tests[-1][0],
                T,
                len(str(max(tests[-1][1]))),
                sum(1 for x in tests[-1][1] if x),
                flush=True,
            )
        assignment.append((T, i))
    print("tests", len(tests), "planes", len(cases))
    Path("parity.json").write_text(json.dumps(tests) + "\n")


if __name__ == "__main__":
    pick()
