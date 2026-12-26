"""Hadamard block certificates for the three-versus-two split.

Run from the repository root with venv/bin/python sprint/a17/rotation/check_block.py.
All data and arithmetic of the finite proof are integral or rational.
"""
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check_line14 import CUTS, I, RELABEL, ROWS, scalar_check

# Edges in the triple and in its two stars.
A = [0, 1, 4]
STARS = ([2, 5, 7], [3, 6, 8])
M = STARS[0]+STARS[1]
# H numbers of cut separations on each triple edge among 4 columns.
PATTERNS = [(0,4,4), (2,2,4), (1,3,4), (2,3,3)]
SCALE = 120000


def profile(index):
    c, m, tail = ROWS[index]
    f = [25*k*k for k in range(13)] + tail
    if index == 0:
        f[15] = 5950
    scalar_check(c, m, f)
    return np.array(f, dtype=I)


def certificates(index):
    raw = np.loadtxt(HERE/f"cert{index}.txt", dtype=I)
    assert raw.shape[1] == 17 and set(raw[:,0]) == {-1, 0, 1, 2, 3}
    assert raw[:,1:].min() >= 0 and raw[:,1:].max() <= 1000
    return raw


def weight_bank(raw):
    w = raw[:,1:11]
    gcd = np.gcd.reduce(w,axis=1)
    assert gcd.min() > 0
    w = w//gcd[:,None]
    bank = np.unique(w[:,np.array(RELABEL)].reshape(-1,10), axis=0)
    assert (bank @ CUTS.T).min() > 0
    assert (bank == np.array([0]*4+[1]*6)).all(axis=1).any()
    return bank


def first_filter(bank):
    """Apply the unrestricted triangle, mixed and pair caps."""
    sets = np.array(list(combinations_with_replacement(range(10),10)), dtype=I)
    assert len(sets) == 92378
    n = CUTS[sets].sum(axis=1)
    for start in range(0,len(bank),32):
        w = bank[start:start+32]
        cap = 4*(w[:,A].sum(axis=1)-w[:,A].min(axis=1)+w[:,9])
        cap += 2*w[:,M].sum(axis=1)
        n = n[((n-8) @ w.T+cap > 0).all(axis=1)]
    return n


def block_mesh(f):
    """Compute signed costs with edge 01 chosen shortest, in units 1/240."""
    triples = set()
    for step in (4,6):
        for b in range(0,241,step):
            for c in range(0,480,step):
                if b <= min(c,480-c,abs(b-c),480-abs(b-c)):
                    triples.add((0,b,c))
    x = np.array(sorted(triples), dtype=I)
    b,c = x[:,1],x[:,2]
    active = sum((v%12==0).astype(I) for v in (b,c,b-c,b+c,2*b-c,b-2*c))
    x = x[active>=2]
    i,j = np.array([[0,1],[0,2],[1,2]]).T
    t = np.abs(x[:,i]-x[:,j])
    t = np.minimum(t,480-t)
    regular = (t[:,0]<=120)&(t[:,1]>=120)&(t[:,2]>=120)
    irregular = (t[:,0]>=120)|(t[:,1]<=120)|(t[:,2]<=120)
    assert (regular|irregular).all()
    # Candidate positions of the fourth phase. Its cost has period one.
    turns = (x[:,:,None]+12*np.arange(20)).reshape(len(x),60)
    half = (x[:,i]+x[:,j])//2
    y = np.hstack([turns, half, half+120])%240
    d = np.abs(x[:,None,:]-y[:,:,None])
    d = np.minimum(d,480-d)
    k,r = np.divmod(np.arange(241),12)
    cost = f[k]*(12-r)+f[np.minimum(k+1,20)]*r
    assert cost[0] == 0 and cost[-1] == SCALE and np.diff(cost).min() > 0
    q = cost[t]-SCALE*np.array([0,1,1])
    h = SCALE-cost[d]-cost[240-d]
    u = cost[d]-cost[240-d]
    s = u[:,:,j]*np.array([1,-1,-1])
    # G = 1 - (|u_i+s| - |u_i-s|)/2
    g = SCALE-(np.abs(u[:,:,i]+s)-np.abs(u[:,:,i]-s))//2
    v = np.concatenate([-h,g],axis=2)
    return q,v,regular,irregular


def four_point_check(data):
    """Extra K4 test when one exceptional column is assigned the edge 01."""
    q,v,regular,irregular = data
    for e,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
        total = 10*(q[:,e,None] + v[:,:,i] + v[:,:,j])
        g = v[:,:,3+e]
        if e == 0:
            assert (total+g)[regular].max() <= 0
            assert (total-g)[irregular].max() <= 0
        else:
            assert (total+g).max() <= 0


def block_costs(data, h, cert):
    """Maximize each weighted column charge exactly, including both stars."""
    q,v,regular,irregular = data
    w = cert[:,:10]
    for b,star in enumerate(STARS):
        z = cert[:,10+3*b:13+3*b]
        assert (z[:,h%2==0] == 0).all()
        for i in range(3):
            assert (z.sum(axis=1)-z[:,2-i] <= w[:,star[i]]).all()
    maxima = []
    for a in range(3):
        edges = [a]+[e for e in range(3) if e!=a]
        points = [2-e for e in edges[::-1]]
        t = 2*w[:,A][:,edges] @ q.T
        for b,star in enumerate(STARS):
            z = cert[:,10+3*b:13+3*b]
            coeff = np.hstack([w[:,star][:,points],z[:,edges]])
            val = coeff @ v.reshape(-1,6).T
            t += val.reshape(len(w),len(v),66).max(axis=2)
        for group in (regular,irregular):
            maxima.append(t[:,group].max(axis=1))
    return np.column_stack(maxima)


def check_pattern(n, data, h, cert):
    maxima = block_costs(data,h,cert)
    x = np.full(10,2,dtype=I)
    x[A] = h
    x[9] = 4
    perms = [p for p in RELABEL if p[9]==9 and np.array_equal(x[p],x)]
    cases = 0
    for regular in product(*(range(5-k) for k in h)):
        counts = np.ravel(np.column_stack([regular,4-h-regular]))
        gap = n+x-8
        cases += len(gap)
        # When one low occurrence is irregular, the four-point check can
        # charge that pair to the two stars together with no net error.
        for e,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
            if h[e]%2 == 0 and counts[2*e+1] == 1:
                sub = [A[e],9]+[star[k] for star in STARS for k in (i,j)]
                gap = gap[gap[:,sub].sum(axis=1)>0]
        for p in perms:
            order = [A.index(p[e]) for e in A]
            dims = [2*e+b for e in order for b in (0,1)]
            err = maxima[:,dims] @ counts
            weighted = gap @ cert[:,p].T - cert[:,10:].sum(axis=1)
            gap = gap[(2*SCALE*weighted+err>0).all(axis=1)]
        assert not len(gap), (h,counts,gap[:4])
    print("Pattern",h,"cases",cases,"certificates",len(cert),flush=True)


def check(index):
    f = profile(index)
    raw = certificates(index)
    w = weight_bank(raw)
    n = first_filter(w)
    data = block_mesh(f)
    print("Profile",index,"weights",len(w),"surviving multisets",len(n),
          "triangle vertices",len(data[0]),flush=True)
    four_point_check(data)
    for j,h in enumerate(PATTERNS):
        check_pattern(n,data,np.array(h),raw[raw[:,0]==j,1:])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are active")
    for idx in (0,3):
        check(idx)
