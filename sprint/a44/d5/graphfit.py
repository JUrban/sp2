"""Optional LP search for the projected clique polynomials."""
import numpy as np
from scipy.special import eval_gegenbauer
from scipy.optimize import linprog

from graph import rows


def fit(j, size, slope, s=.12, deg=9):
    rho = (3-j)/2
    k = np.arange(deg+1)
    w = eval_gegenbauer(k, rho, 1)

    def mat(x):
        return eval_gegenbauer(k, rho, np.asarray(x)[:, None])/w

    def derivative(x):
        v = np.zeros((len(x), len(k)))
        y = eval_gegenbauer(k[1:]-1, rho+1, np.asarray(x)[:, None])
        v[:, 1:] = 2*rho*y/w[1:]
        return v

    lo = ((2*j+2)*s-j)/(j+2)
    hi = [.505, .373, .318][j]
    D = derivative(np.linspace(lo, hi, 200))
    samples = mat(np.linspace(-1, lo, 12001))
    A = np.vstack([samples, mat([1/(j+2)]), -D, D])
    b = np.r_[np.zeros(len(samples)), 1., np.zeros(len(D)), np.full(len(D), slope)]-3e-6
    C = np.ones(deg+1)
    C[0] -= size
    # SciPy forwards the threads option to HiGHS with an OptimizeWarning.
    res = linprog(C, A, b, method='highs-ipm', options={'threads': 1})
    if not res.success:
        raise ValueError(res.message)
    rounded = np.rint(res.x*1e7).astype(int)
    return np.trim_zeros(rounded, 'b').tolist()


if __name__ == '__main__':
    fitted = [fit(j, size, slope) for j, (size, slope) in
              enumerate([(45, 9), (14.4, 5), (6.6, 3)])]
    print(fitted)
    print('Same coefficients as graph.py', fitted == rows)
