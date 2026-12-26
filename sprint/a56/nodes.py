"""Numerical Hermite interpolation and dual Newton iteration for radial polynomials."""
import math
from pathlib import Path
import sys
import numpy as np
from flint import arb, arb_mat, ctx, fmpq as Q

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'a18'))
from fit import vector, rat


def matrix(n, points, s, precision):
    """As in a18/hermite.py, with an explicit precision for the numerical solve."""
    d = 2*len(points)+1
    ctx.prec = precision
    rows = [[(-1)**i for i in range(d+1)]]
    for j,t in enumerate(np.r_[s,points]):
        u = abs(t)
        v = vector(n,d,u)
        logw = (n/2-1)*math.log(u)-u/2-math.lgamma(n/2)-n/2*math.log(2)
        scale = arb(logw).exp()
        if t < 0:
            v[1::2] = [-x for x in v[1::2]]
        rows.append([x * scale for x in v])
        if j:
            sign = -1 if t < 0 else 1
            g = scale/arb(u)
            derivative = [i*(v[i]-sign*v[i-1])*g for i in range(1,d+1)]
            rows.append([arb(0)] + derivative)
    return arb_mat(rows)


def solve(n, points, s, precision=320, bits=96, epsilon=1e-15):
    d = 2*len(points)+1
    A = matrix(n,points,s,precision)
    rhs = [arb(1),arb(-epsilon)]
    for t in points:
        damp = math.exp(-0.25*max(0,abs(t)-4*d-1.3*n))
        rhs.extend([arb(epsilon*damp*(-1 if t>0 else 1)),arb(0)])
    z = A.solve(arb_mat([[x] for x in rhs]),algorithm='approx')
    grid = 2**bits
    coefficients = [int((u.mid()*grid).floor().unique_fmpz()) for u in z.entries()]
    return dict(
        dimension=n, s0=rat(s), laguerre=coefficients,
        physical_cuts=[rat(t) for t in sorted(points) if t > 0],
        fourier_cuts=[rat(-t) for t in sorted(points, reverse=True) if t < 0],
    )


def polish(n, points, s, precision=320, clip=2.):
    """One approximate Newton update from the dual quadrature rule."""
    points = np.array(points)
    d = 2*len(points)+1
    A = matrix(n,points,s,precision)
    target = arb_mat([[1] for _ in range(d+1)])
    weights = A.transpose().solve(target,algorithm='approx')
    values = np.array([float(t) for t in weights.entries()])
    v = values[2::2]
    w = values[3::2]
    step = w/(v-w*((n/2-1)/abs(points)-.5))
    print('dual',values[:2],np.percentile(step,[0,10,50,90,100]),np.sum(v*points>0),flush=True)
    return points+np.sign(points)*np.clip(step,-clip,clip)
