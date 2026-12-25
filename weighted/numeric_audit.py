"""Independent numerical diagnostics for the logarithmic-weight integral."""

import csv
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.special import logsumexp, roots_jacobi, roots_legendre


def spectrum(n, k):
    alpha, beta = (n-1)/2, (n-3)/2
    j = np.arange(k, dtype=float)
    w = 2*j + alpha + beta
    diagonal = (beta**2-alpha**2)/(w*(w+2))
    j, w = j[1:], w[1:]
    off_diagonal = np.sqrt(4*j*(j+alpha)*(j+beta)*(j+alpha+beta)/(w**2*(w**2-1)))
    return eigvalsh_tridiagonal(diagonal, off_diagonal)


def mesh(limit, bands, order):
    nodes, weights = roots_legendre(order)
    stops = sorted({0, limit, *(x for x in bands if 0 < x < limit)})
    mapped = [((a+b)/2 + (b-a)*nodes/2, (b-a)*weights/2) for a,b in zip(stops, stops[1:])]
    x, w = (np.concatenate(values)[:, None] for values in zip(*mapped))
    y_ratio, conditional = roots_jacobi(order, 1, 1)
    return x, x*y_ratio, w, conditional*0.75


def integral(n, roots, v, order, clip=math.inf):
    N, s = n-1, roots[-1]
    c = (1-s)/N
    decay = (1-s)*math.exp(-v/N)-0.5
    limit = N*math.log((1+math.sqrt(1+2*decay))/(2*decay))
    x, y, weights, conditional = mesh(min(clip, limit),
        (v, 4, 8, 16, 24, 32, 64, 128, 256, 512, 1024, 2048, 4096, 8192), order)
    offset = -(1-s)*np.expm1((x-v)/N) + 2*np.sinh(y/(2*N))**2
    t = s + offset
    physical = (t > -1) & (t < 1)
    sign = np.where(physical, np.sign(offset), 0)
    with np.errstate(divide='ignore', invalid='ignore'):
        log_integrand = np.log(np.abs(offset/c))
        log_integrand += np.where(physical, (n-3)/2*(np.log1p(-t*t)-math.log1p(-s*s)), 0)
        for root in roots[:-1]:
            log_integrand += 2*(np.log(np.abs(t-root))-math.log(s-root))
    log_integrand += np.log(weights) + 3*np.log(x) - x - math.log(6) + np.log(conditional)
    magnitude, total_sign = logsumexp(log_integrand, b=sign, return_sign=True)
    return float(total_sign*math.exp(magnitude))


def sampled_envelope(n, roots, D, v):
    N, s = n-1, roots[-1]
    c, h = (1-s)/N, 16/N
    E = math.exp(h)
    Q = math.cosh(h)/(2*(1-s)*N)
    gaps = 1/(s-roots[:-1])
    L = 2*np.sum(gaps) - (n-3)*s/(1-s*s)
    H = 1.5*np.sum(gaps**2) + (n-3)*(1+s*s)/(2*(1-s*s)**2)
    x,y,w,conditional = mesh(16, (v,), 80)
    polynomial = (v-x+Q*y*y + L*c*E*E*((v-x)**2+2*D*Q*y*y+Q**2*y**4)
                  + H*c*c*E**3*np.abs(x-v)**3)
    return float(np.sum(polynomial*(w*x**3*np.exp(-x)/6)*conditional))


if __name__ == '__main__':
    with Path(__file__).with_name('certificates.csv').open() as stream:
        rows = {int(r['dimension']): r for r in csv.DictReader(stream)}
    print('dimension v integral-through-16 integral-full-support envelope')
    for n in (97, 256, 1024, 4096):
        row = rows[n]
        roots = spectrum(n, int(row['degree']))
        assert float(row['left']) < roots[-1] < float(row['right'])
        D = float(row['D'])
        for label, v in [('−D', -D), ('0', 0), ('D/2', D/2), ('D', D)]:
            central = integral(n, roots, v, 80, clip=16)
            full = integral(n, roots, v, 80)
            check = integral(n, roots, v, 120)
            assert full < 0 and math.isclose(full, check, rel_tol=2e-6, abs_tol=1e-10)
            if v >= 0:
                envelope = sampled_envelope(n, roots, D, v)
                assert central <= envelope < 0
                print(n, label, f'{central:.9g}', f'{full:.9g}', f'{envelope:.9g}', flush=True)
            else:
                print(n, label, f'{central:.9g}', f'{full:.9g}', 'sign-only', flush=True)
