import numpy as np, sys
from scipy.optimize import linprog
from scipy.special import eval_gegenbauer as GP
from math import comb


def tab(n=6900):
    K = 36
    t = np.linspace(-1, 0.50, 4001)
    B = lambda j, t=t: GP(j, 7, t) / GP(j, 7, 1)
    P = np.array([B(i) for i in range(1, K + 1)])
    for j in range(1, 9):
        h = comb(j + 15, 15) - (comb(j + 13, 15) if j >= 2 else 0)
        ell = n / h

        def solve(C):
            r = linprog(-C, -P, np.ones(K), np.ones((1, len(t))), [n - 1])
            return 1 - r.fun

        energy = solve(B(j))
        t2 = solve(B(j) ** 2)
        var = (t2 - ell) * n
        print(
            j,
            "ell %.3g p %.3g trace %.3g var %.3g dmax %.3g" % (ell, energy, t2, var, np.sqrt(var)),
            flush=True,
        )


if __name__ == "__main__":
    tab(int(sys.argv[1]))
