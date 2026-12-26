"""Refit the harmonics and the common positive Gram scale of existing proofs."""
import sys,json
from pathlib import Path
from fractions import Fraction
from strong_verifier import HERE, A09, bases, canonical
from certificate import check_pair,Q
from fit import run
import numpy as np
from scipy.optimize import linprog
sys.path.append(str(A09/'strong'))
from shrink import Shrink


def optimize(model,margin,scaled=False,power=None):
    """Exchange all candidate critical points, including very near -1."""
    c=model.c
    T=.5/(1-c)
    g=model.raw(np.array([1-T/2,np.sqrt(T)/2,c,1/(2*np.sqrt(T))]))
    rows=np.vstack([(g[0]+2*g[1])/3,(g[2]+2*g[3])/3,
                    model.raw(np.linspace(-1,.5,161))])
    if power is not None:
        # Include weighted constraints at sampled triangles as in a19/shrink.py.
        grid=np.linspace(1,T+5e-5,13)
        i,j=np.triu_indices(len(grid))
        A,B=grid[i],grid[j]
        X=model.raw((A+B-1)/(2*np.sqrt(A*B)))
        Y=model.raw((1+B-A)/(2*np.sqrt(B)))
        Z=model.raw((1+A-B)/(2*np.sqrt(A)))
        a,b=A[:,None]**power,B[:,None]**power
        rows=np.vstack([rows[2:],(X+a*Y+b*Z)/(1+a+b)])
    C=np.polynomial.Chebyshev
    d=2*model.d
    nodes=np.cos(np.linspace(0,np.pi,d+1))
    u=.75*nodes-.25
    coeff=np.polynomial.chebyshev.chebfit(nodes,model.raw(u),d)
    # High-dimensional normalized harmonics can be too small for the LP.
    # Rescale variables to keep the corresponding columns significant.
    q=np.r_[1.,np.sqrt(model.diag).clip(max=1e6)] if scaled else 1.
    for it in range(32):
        res=linprog(model.obj*q,A_ub=rows*q,b_ub=np.full(len(rows),-1-margin),
                    options=dict(threads=1,primal_feasibility_tolerance=1e-9,
                                 dual_feasibility_tolerance=1e-9))
        if not res.success: raise ValueError(res.message)
        z=res.x*q
        roots=C(coeff@z).deriv().roots()
        points=np.real(roots[np.abs(roots.imag)<1e-5])
        x=.75*points[abs(points)<=1]-.25
        add=model.raw(x)
        test=1+add@z
        if test.max(initial=-1)<-.4*margin:
            print(model.n,c,'M',round(z@model.obj+1,7),'s',z[0],flush=True)
            return z
        rows=np.vstack([rows,add[test>-margin]])
    raise ValueError('stationary point exchange did not converge')


def reweight(w):
    model=Shrink(w)
    try:
        z=optimize(model,5e-7,model.n>=38)
    except ValueError:
        z=optimize(model,5e-7,model.n<38)
    x=[str(Fraction(float(r))) for r in z]
    check_pair(w,Q(x[0]),list(map(Q,x[1:])))
    return dict(base=w,scale=x[0],harmonics=x[1:])


def generate(n):
    files=[]
    (HERE/'work').mkdir(exist_ok=True)
    for source,path in bases(n).items():
        w=canonical(json.loads(path.read_bytes()))
        proof=reweight(w)
        del proof['base']
        proof['source']=source
        dest=HERE/'work'/('compact_'+source)
        dest.write_text(json.dumps(proof))
        files.append(dest)
    return files


if __name__=='__main__':
    for n in list(map(int,sys.argv[1:])) or range(17,24):
        run(n,generate(n))
