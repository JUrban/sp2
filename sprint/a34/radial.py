"""Rigorous check of the weighted graph projection. The eigensolver is untrusted."""
from fractions import Fraction
from pathlib import Path
import sys
sys.dont_write_bytecode = True
sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "lead" / "paths"))
from fast import setup, A, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")


def propose(count,edge):
    from scipy.sparse import coo_matrix, eye
    from scipy.sparse.linalg import eigsh, splu
    import numpy as np
    pairs=list(edge)
    weights=np.fromiter(edge.values(),float)*2.**-60
    B=coo_matrix((weights,np.array(pairs).T),shape=(count,)*2).tocsc()
    B=B+B.T
    z=np.ones(count)
    lam=eigsh(B,k=1,which="LA",v0=z,tol=1.e-10,return_eigenvectors=False)[0]
    # Inverse iteration with an M-matrix preserves relative accuracy in the tail.
    L=splu((lam+1.e-9)*eye(count,format='csc')-B)
    for _ in range(5):
        z=L.solve(z)
        z/=z.max()
    return [max(0,round(float(x)*2.**512)) for x in z]


def certify(n,k,root,edge,v):
    assert len(root)==len(v) and all(type(z)==int and z>=0 for z in v)
    assert any(v)
    y=[0]*len(v)
    for (i,j),w in edge.items():
        y[i]+=w*v[j]
        y[j]+=w*v[i]
    p=min((a<<20)//u for a,u in zip(y,v) if u)
    assert 0<p<2**80
    lam=A(p)/2**80
    M=sum(x*z for x,z in zip(root,v))
    rank=A.bin_uiui(n+k-4,k)*(2*k+n-3)/(n-3)
    assert rank>0 and M>0
    P=M**2/(rank*sum(z*z for z in v))
    den=2-lam**(A(n)/2)*(2+n*(1-lam))
    assert den>0
    return P*((1-lam)/2)**(A(n)/2)*(n+2)/den


def bound(n,k,ranges,v=None):
    assert type(n)==type(k)==int
    assert all(type(z)==int for row in ranges for z in row)
    ctx.prec=160
    root,edge=setup(n,k,ranges)
    if v is None:
        v=propose(len(root),edge)
    return certify(n,k,root,edge,v)
