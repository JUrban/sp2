from geometry import *
from scipy.optimize import minimize


def frame_sets():
    A = {x: a for x, a in zip(singular, frames())}
    for t in odd:
        i = next(x for x in singular if x ^ t in A and not q(x ^ t))
        a, b = A[i], A[i ^ t]
        ii, jj = np.where(a @ b.T == -4)
        U = a[ii] + b[jj]
        assert len(set(map(tuple, U))) == 512
        A[t] = U
    return A


def basic(B=(1, 2, 4, 128), n=10):
    S = span(B)[1:]
    A = frame_sets()
    a = np.vstack([A[s] for s in S])
    v = np.concatenate([np.full(len(A[s]), 1 / len(A[s])) for s in S])

    def fun(y):
        f = a @ y
        return 1 + np.cos(f) @ v, -(v * np.sin(f)) @ a

    rng = np.random.default_rng(116)
    for z in range(n):
        r = minimize(fun, rng.random(16) * np.pi * 2, jac=True, method="BFGS", tol=1e-10)
        if z < 3:
            print("at", np.round(r.x / np.pi, 4))
        print("%10.8g" % r.fun, "by label", np.round([np.cos(A[s] @ r.x).mean() for s in S], 3))


if __name__ == "__main__":
    basic()
