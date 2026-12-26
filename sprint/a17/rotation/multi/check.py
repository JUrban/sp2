"""Simultaneous pure four-space count. Run from repository root without -O."""
from pathlib import Path
from itertools import combinations_with_replacement
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check_block import (CUTS, I, RELABEL, A, M, STARS, SCALE, PATTERNS, profile,
                         certificates, weight_bank, block_mesh, block_costs,
                         four_point_check)
from check_mixed import check_row

UNIT = 2*SCALE
# Choose a relabeling mapping edge 34 (index 9) to each desired outside pair.
PERM = [next(p for p in RELABEL if p[9]==i) for i in range(10)]


def patterns():
    """Triangle column counts in the six bins 01R,01I,02R,02I,12R,12I."""
    b = np.array([np.bincount(r,minlength=6)
                  for r in combinations_with_replacement(range(6),4)],dtype=I)
    x = np.full((len(b),10),2,dtype=I)
    x[:,A] = 4-b[:,::2]-b[:,1::2]
    x[:,9] = 4
    assert b.shape == (126,6)
    return x,b


X,B = patterns()


def cap(w):
    a = w[:,A]
    return 4*(a.sum(axis=1)-a.min(axis=1)+w[:,9])+2*w[:,M].sum(axis=1)


def lookup(w):
    """Retrieve the index of the transformed weight for any permutation."""
    table = {tuple(x):i for i,x in enumerate(w)}
    return lambda p: np.array([table[tuple(x)] for x in w[:,p]])


def zero_multipliers(w,data):
    """All six column maxima at z=0. Batch the two star terms as in block_costs."""
    q,v,reg,irr = data
    d = np.empty((len(w),6),dtype=I)
    h = np.ascontiguousarray(v[:,:,:3].reshape(-1,3),dtype=np.int32)
    assert abs(h).max() <= SCALE and w.max() <= 1000
    for i in range(0,len(w),96):
        sl = slice(i,i+96)
        t = 2*w[sl][:,A]@q.T
        for star in STARS:
            coef = np.ascontiguousarray(w[sl][:,star],dtype=np.int32)
            val = coef@h.T  # 3 products of magnitude at most 120000000 each
            t += val.reshape(len(coef),len(q),66).max(axis=2)
        d[sl,0] = t[:,reg].max(axis=1)
        d[sl,1] = t[:,irr].max(axis=1)
    get = lookup(w)
    for a in range(1,3):
        p = next(p for p in RELABEL if p[9]==9 and p[0]==A[a])
        d[:,2*a:2*a+2] = d[get(p),:2]
    return d


def table_costs(raw,w,data):
    """Bounds for all block types against all weights, in units of 1/240000."""
    q = X@w.T*UNIT + B@zero_multipliers(w,data).T
    q = np.minimum(q,cap(w)[None,:]*UNIT)
    table = {tuple(x):i for i,x in enumerate(w)}
    for j,h in enumerate(PATTERNS):
        cert = raw[raw[:,0]==j,1:]
        d = block_costs(data,np.array(h),cert)
        for p in RELABEL:
            if p[9]!=9:
                continue
            order = [A.index(p[e]) for e in A]
            mask = (X[:,A]==np.array(h)[order]).all(axis=1)
            dims = [2*e+r for e in order for r in (0,1)]
            for i,z in enumerate(cert):
                wt = z[p]
                g = np.gcd.reduce(wt)
                k = table[tuple(wt//g)]
                num = (X[mask]@wt-z[10:].sum())*UNIT + B[mask]@d[i,dims]
                q[mask,k] = np.minimum(q[mask,k],(num+g-1)//g)
    four_point_check(data)
    for e,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
        wt = np.zeros(10,dtype=I)
        wt[[A[e],9]+[star[k] for star in STARS for k in (i,j)]] = 1
        mask = (X[:,A[e]]%2==0)&(B[:,2*e+1]==1)
        k = table[tuple(wt)]
        q[mask,k] = np.minimum(q[mask,k],X[mask]@wt*UNIT)
    return q


def layouts(k):
    """Unordered lists of k outside pairs, up to simultaneous relabeling."""
    perms = np.array(RELABEL)
    out = set()
    for p in combinations_with_replacement(range(10),k):
        out.add(max(tuple(sorted(x)) for x in perms[:,p]))
    return sorted(out)


def screen(cases,arrays):
    # Each candidate indexes one row in every summand array.
    for j in range(0,arrays[0].shape[1],16):
        if not len(cases):
            break
        val = sum(a[cases[:,i],j:j+16] for i,a in enumerate(arrays))
        cases = cases[(val>0).all(axis=1)]
    return cases


def cartesian(arrays):
    return np.indices(tuple(map(len,arrays)),dtype=np.int32).reshape(len(arrays),-1).T


def survivors(w,q,layout):
    """Exhaust cut multisets, then all H tuples, then all regularity counts."""
    get = lookup(w)
    keys = [get(PERM[i]) for i in layout]
    nc = 14-4*len(layout)
    multisets = list(combinations_with_replacement(range(10),nc))
    n = CUTS[np.array(multisets,dtype=int)].sum(axis=1)
    total = sum(cap(w)[r] for r in keys)
    for j in range(0,len(w),80):
        part = slice(j,j+80)
        n = n[((n-8)@w[part].T + total[part]>0).all(axis=1)]
    base = (n-8)@w.T*UNIT
    h,inv = np.unique(X[:,A],axis=0,return_inverse=True)
    groups = [np.flatnonzero(inv==i) for i in range(len(h))]
    m = np.array([q[g].max(axis=0) for g in groups])
    coarse = [base]+[m[:,r] for r in keys]
    left = screen(cartesian(coarse),coarse)
    if not len(left):
        return []
    all_cases = []
    for i,*hs in left:
        lists = [np.array([i])]+[groups[j] for j in hs]
        cases = cartesian(lists)
        for k,r in enumerate(lists):
            cases[:,k] = r[cases[:,k]]
        all_cases.append(cases)
    rem = screen(np.vstack(all_cases),[base]+[q[:,r] for r in keys])
    return [(n[row[0]],layout,row[1:]) for row in rem]


def canonical(n,layout,types):
    """Mark each outside pair 25 and each triangle edge 5*regular+irregular."""
    marks = []
    for lab,t in zip(layout,types):
        p = PERM[lab]
        v = np.zeros(10,dtype=I)
        v[np.array(p)[A]] = 5*B[t,::2]+B[t,1::2]
        v[lab] = 25
        marks.append(v)
    return min((tuple(n[p]),tuple(sorted(tuple(v[p]) for v in marks)))
               for p in RELABEL)


def residual(line,w,data):
    r = np.array(list(map(int,line.split())),dtype=I)
    n = r[:10]
    layout = r[10:13][r[10:13]>=0]
    types = r[13:16][r[13:16]>=0]
    assert len(types)==len(layout) and len(types) in (2,3)
    assert layout.max()<10 and types.max()<len(B) and n.min()>=0 and n.max()<=6
    count = r[16]
    assert 0<count<=20
    ix,coef = r[17:17+2*count].reshape(-1,2).T
    assert ix.min()>=0 and ix.max()<len(w)
    assert coef.min()>0 and coef.max()<=10**8
    weight = coef@w[ix]
    assert weight.sum()<=10**10
    z = r[17+2*count:].reshape(len(types),6)
    assert z.min()>=0 and z.max()<=10**10
    total = UNIT*(weight@(n-8)-z.sum())
    for i,(lab,t) in enumerate(zip(layout,types)):
        wt = weight[PERM[lab]]
        row = np.r_[wt,z[i]][None,:]
        d = block_costs(data,X[t,A],row)[0]
        total += UNIT*(wt@X[t])+d@B[t]
    assert total<=0, (n,layout,types,total)
    return canonical(n,layout,types)


def check(idx):
    raw = certificates(idx)
    w = weight_bank(raw)
    data = block_mesh(profile(idx))
    q = table_costs(raw,w,data)
    left = set()
    for k in (2,3):
        for layout in layouts(k):
            rem = survivors(w,q,layout)
            print('Profile',idx,'pairs',''.join(map(str,layout)),
                  'remaining',len(rem),flush=True)
            left.update(canonical(*case) for case in rem)
    rows = (HERE/f'wt{idx}.txt').read_text().splitlines()
    verified = {residual(line,w,data) for line in rows}
    assert left==verified
    print('Profile',idx,'verified residual orbits',len(left),flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so assertions are active')
    for c,tail in [(400,[4260,5000,5950,7300,8200,8950,9500,10000]),
                   (380,[4260,5000,5850,7210,8200,8950,9500,10000]),
                   (350,[4260,4950,5850,6975,8250,8900,9500,10000])]:
        check_row(c,tail)
    for idx in (0,3):
        check(idx)
