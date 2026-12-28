from transport import *

raw = 0
n = int(sys.argv[1])
M = int(sys.argv[2])
z = bounds(M)
r, m = data(raw=raw, lim=87, merge=0.35)
q, t = quartets(r)
A, B = build(r, m, q, t, z, n, 1, 0, cut=44)


def test(k, b, limit=60):
    C = B.getrow(k).toarray().ravel() * (1 - np.cos(8 * np.pi * b * t))
    res = linprog(
        -C,
        A_ub=A,
        b_ub=np.zeros(A.shape[0]),
        A_eq=B,
        b_eq=np.ones(len(r)),
        method="highs-ds",
        options={"time_limit": limit, "threads": 1},
    )
    v = -res.fun if res.success else res.message
    print(k, "r", r[k], v, flush=True)


for k in range(9, 15):
    test(k, 0.742)
