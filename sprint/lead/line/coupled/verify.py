"""A varying Hadamard four-space and an exceptional three-space.
All decisive arithmetic is integral. See README.md for the two block bounds.
"""
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
import sys
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")
A17=Path(__file__).resolve().parents[3]/"a17"
sys.path[:0]=[str(A17/"three"),str(A17/"rotation"),str(A17)]
from check_line14 import EDGES, CUTS, weights
from check import TEMPLATES
from check_scalar import VALUES
from check_block import block_mesh, block_costs, four_point_check, SCALE, PATTERNS, STARS, A

I=np.int64
W=weights(TEMPLATES).astype(I)
K=9*2*SCALE*40
pairs=((0,1),(0,2),(1,2))
assert K%72==0 and W.shape==(225,10) and W.min()>=0 and W.max()<=16
assert (W@CUTS.T).min()>0 and EDGES==tuple(combinations(range(5),2))
assert STARS==([2,5,7],[3,6,8]) and A==[0,1,4]


def parts(triple):
    front=[e for e,(i,j) in enumerate(EDGES) if i in triple and j in triple]
    single,=[e for e,(i,j) in enumerate(EDGES) if i not in triple and j not in triple]
    stars=[[e for e,(i,j) in enumerate(EDGES) if (i==k and j in triple) or
            (j==k and i in triple)] for k in EDGES[single]]
    assert list(map(len,stars))==[3,3] and len(front)==3
    return front,single,stars


def three_prices(triple):
    t,p,stars=parts(triple)
    wt=W[:,t]
    R=3*K*W[:,p]+11*(K//9)*W[:,stars[0]+stars[1]].sum(axis=1)
    raw=R+3*K*(wt.sum(axis=1)-wt.min(axis=1))
    # Large triangle edges. If S is their total, use both 9-S star bounds.
    star_minimum=sum(W[:,star].min(axis=1) for star in stars)
    strong=raw-(2*K//3)*np.minimum(wt.min(axis=1),star_minimum)
    prices=[strong]
    # One designated small triangle edge, of cost at most 3/8.
    for j in range(3):
        others=np.delete(wt,j,axis=1)
        prices.append(R+3*K*others.sum(axis=1)+3*(K//8)*np.maximum(0,wt[:,j]-others.min(axis=1)))
    return raw,np.asarray(prices)


def first_filter():
    sets=np.array(list(combinations_with_replacement(range(10),7)),dtype=I)
    assert len(sets)==11440
    N=CUTS[sets].sum(axis=1)
    raw4=4*K*(W[:,9]+W[:,A].sum(axis=1)-W[:,A].min(axis=1))+2*K*W[:,STARS[0]+STARS[1]].sum(axis=1)
    for tri in combinations(range(5),3):
        raw3,prices=three_prices(tri)
        n=N
        for i in range(0,len(W),16):
            s=slice(i,i+16)
            n=n[(K*((n-8)@W[s].T)+raw3[s]+raw4[s]>0).all(axis=1)]
        print("Triangle",tri,"multisets",len(n),flush=True)
        yield tri,n,prices


def prices_z(data,h,indices,z):
    # Bound K times the error above the displayed integer block costs.
    cert=np.column_stack([40*W[indices],z])
    d=block_costs(data,h,cert)
    return 9*d,18*SCALE*z.sum(axis=1)


def generate_prices(data,h):
    zero=np.zeros((len(W),6),dtype=I)
    yield prices_z(data,h,slice(None),zero)
    odd=np.flatnonzero(h%2)
    if not len(odd):
        return
    assert len(odd)==2
    for j in (1,2,3,4):
        z=zero.copy()
        for b,star in enumerate(STARS):
            common,=set(pairs[odd[0]]) & set(pairs[odd[1]])
            for e in odd:
                u,v=pairs[e]
                low=np.minimum(W[:,star[u]],W[:,star[v]])
                z[:,3*b+e]=j*np.minimum(10*low,5*W[:,star[common]])
        yield prices_z(data,h,slice(None),z)
    if list(h)==[1,3,4]:
        # Asymmetric multipliers for the last three cases.
        for left,right in [(24,0),(16,24)]:
            z=zero.copy()
            for b,star in enumerate(STARS):
                top=W[:,star[0]]
                z[:,3*b]=np.minimum(left*top,(left if right==0 else 40)*W[:,star[1]])
                z[:,3*b+1]=np.minimum(right*top,40*W[:,star[2]])
            yield prices_z(data,h,slice(None),z)


def prove(h,inputs,data):
    x=np.full(10,2,dtype=I)
    x[A]=h
    x[9]=4
    costs=list(generate_prices(data,h))
    count=0
    worst=-(10**16)
    for regular in product(*(range(5-y) for y in h)):
        m=np.ravel(np.column_stack([regular,4-h-regular]))
        assert m.min()>=0 and m.sum()==4
        err=np.min([d@m-r for d,r in costs],axis=0)
        for e in range(3):
            if h[e]%2==0 and m[2*e+1]==1:
                k4=np.array([int(2-e not in edge) for edge in EDGES])
                i,=np.flatnonzero((W==k4).all(axis=1))
                err[i]=min(0,err[i])
        for a,N,T in inputs:
            E=K*((N+x-8)@W.T)+err
            for price in T:
                gap=(E+price).min(axis=1)
                count+=len(gap)
                worst=max(worst,int(gap.max()))
                assert (gap<=0).all(),(h,m,a,N[gap>0][:3],gap.max())
    print("Pattern",h,"cases",count,"largest minimum",worst,"/",K,flush=True)
    return count


if __name__=="__main__":
    inputs=list(first_filter())
    data=block_mesh(np.array(VALUES,dtype=I))
    assert len(data[0])==1693
    four_point_check(data)
    print("Total",sum(prove(np.array(h,dtype=I),inputs,data) for h in PATTERNS))

