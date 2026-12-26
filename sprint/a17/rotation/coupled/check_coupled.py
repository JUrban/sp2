"""Two Hadamard blocks and a three-dimensional reflection. Exact integer replay."""
from itertools import combinations_with_replacement
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'lead'/'line'/'coupled'))
sys.path.insert(0,str(HERE.parent))
import verify as v
from multi.check import (PERM,X,B,lookup,cap,screen,cartesian,zero_multipliers,RELABEL)

A,I,W,K = v.A,v.I,v.W,v.K
assert K == 360*2*v.SCALE


def layouts():
    """Unordered pairs of outside edges, up to permutations fixing edge 34."""
    perms = np.array([p for p in RELABEL if p[9]==9])
    return sorted(set(max(tuple(sorted(x)) for x in perms[:,p])
                      for p in combinations_with_replacement(range(10),2)))


def table(data):
    """Bounds in units of 1/K, rows indexed by H-block types and columns by W."""
    q = np.minimum(K*cap(W)[None,:],
                   K*(X@W.T)+360*(B@zero_multipliers(W,data).T))
    get = lookup(W)
    for h in v.PATTERNS[2:]:
        costs = list(v.generate_prices(data,np.array(h,dtype=I)))
        for p in RELABEL:
            if p[9]!=9:
                continue
            order = [A.index(p[e]) for e in A]
            mask = np.flatnonzero((X[:,A]==np.array(h)[order]).all(axis=1))
            dims = [2*e+r for e in order for r in (0,1)]
            err = np.min([B[mask]@d[:,dims].T-r for d,r in costs],axis=0)
            # h is relabeled by p, so the input weight is relabeled by p inverse.
            rows = get(np.argsort(p))
            q[mask] = np.minimum(q[mask],K*X[mask]@W.T+err[:,rows])
    v.four_point_check(data)
    for e in range(3):
        k4 = np.array([int(2-e not in edge) for edge in v.EDGES])
        k, = np.flatnonzero((W==k4).all(axis=1))
        mask = (X[:,A[e]]%2==0)&(B[:,2*e+1]==1)
        q[mask,k] = np.minimum(q[mask,k],K*X[mask]@k4)
    return q


def check(q,layout):
    """Exhaust cut multisets, then all H tuples, then all regularity counts."""
    raw,prices = v.three_prices((0,1,2))
    keys = [lookup(W)(PERM[i]) for i in layout]
    multisets = list(combinations_with_replacement(range(10),3))
    assert len(multisets)==220
    n = v.CUTS[np.array(multisets,dtype=int)].sum(axis=1)
    total = raw+K*sum(cap(W)[r] for r in keys)
    n = n[(K*((n-8)@W.T)+total>0).all(axis=1)]
    base = K*((n-8)@W.T)
    h,inv = np.unique(X[:,A],axis=0,return_inverse=True)
    groups = [np.flatnonzero(inv==i) for i in range(len(h))]
    m = np.array([q[g].max(axis=0) for g in groups])
    coarse = [base,prices]+[m[:,r] for r in keys]
    left = screen(cartesian(coarse),coarse)
    all_cases = []
    for i,j,*hs in left:
        lists = [np.array([i]),np.array([j])]+[groups[t] for t in hs]
        cases = cartesian(lists)
        for k,r in enumerate(lists):
            cases[:,k] = r[cases[:,k]]
        all_cases.append(cases)
    if all_cases:
        rem = screen(np.vstack(all_cases),[base,prices]+[q[:,r] for r in keys])
        assert len(rem)==0
    print('Layout',''.join(map(str,layout)),'multisets',len(n),
          'coarse survivors',len(left),'fine tests',sum(map(len,all_cases)),
          'remaining 0',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions are active')
    data = v.block_mesh(np.array(v.VALUES,dtype=I))
    assert len(data[0])==1693
    q = table(data)
    assert q.shape==(126,225)
    for layout in layouts():
        check(q,layout)

