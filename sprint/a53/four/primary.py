"""Rounding and count checks for primary Hadamard blocks. See primary.md."""
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"a17"/"rotation"))
from check_block import (A, CUTS, I, PATTERNS, SCALE, STARS, block_mesh,
                         block_costs, four_point_check)
if not __debug__:
    raise RuntimeError("Enable Python assertions")
assert A==[0,1,4] and STARS==([2,5,7],[3,6,8])
assert PATTERNS[2:]==[(1,3,4),(2,3,3)]

S=SCALE
EDGES=list(combinations(range(5),2))
P0=[25*k*k for k in range(11)] + [3035,3650,4325,5050,6050,7400,8300,8950,9500,10000]
P1=P0[:15]+[5890,7000,8250,8900,9500,10000]

def tenths(w):
    f=np.zeros(21,dtype=I)
    f[::2]=np.array(w,dtype=I)*100
    f[1::2]=(f[::2][:-1]+f[::2][1:])//2
    return f

def columns(index,f):
    f=np.array(f,dtype=I)
    assert (f+f[::-1]<=10000).all()
    data=block_mesh(f)
    q,v,regular,irregular=data
    assert len(q)==1693
    # ell = -sum q + sum h_i, for one outside label.
    ell=-q.sum(axis=1)[:,None]-v[:,:,:3].sum(axis=2)
    loss=ell.min(axis=1)
    assert loss.min()>=0
    if index<2:
        for i,j in combinations(range(3),2):
            assert (100*ell>=47*(v[:,:,3+i]+v[:,:,3+j])).all()
        assert (1000*q[:,0]<=311*loss).all()
        assert (loss[irregular]>=S).all()
        assert (4*q[regular,0]<=loss[regular]).all()
        assert (loss[q[:,0]>=12*f[8]]*5>=4*S).all()
        small=q[:,0]<=12*f[8]
        assert (5*q[small,0]<=loss[small]).all()
        assert (loss[q[:,0]>=12*f[12]]*5>=6*S).all()
        low=q[:,0]<=12*f[12]
        assert (q[low,0,None]+v[low,:,0]+v[low,:,1]).max()<=0
        four_point_check(data)
    else:
        for i in range(3):
            assert (5*ell>=2*v[:,:,3+i]).all()
        assert (3*loss[q[:,0]>=12*f[7]]>2*S).all()
        low=q[:,0]<=12*f[7]
        assert (6*q[low,0]<=loss[low]).all()
    print("Primary profile",index,len(q),"vertices passed")
    return data

def candidates(h,y):
    # Additional rows in units of one.
    if h[0]==1:
        rows=[
            [32,91,0,354,32,0,368,0,123,0,0,0,0,93,123,0],
            [28,28,74,107,91,0,0,224,224,224,0,74,0,0,44,0],
            [0,0,210,317,94,92,194,0,94,0,92,0,0,2,94,0],
        ]
    else:
        rows=[
            [0,88,0,309,88,0,309,0,205,0,0,0,0,0,88,88],
            [81,105,241,0,105,241,0,227,0,0,0,125,86,0,0,0],
        ]
    for row in rows:
        yield row
        yield np.array(row)[[0,1,3,2,4,6,5,8,7,9,13,14,15,10,11,12]]
    y=np.minimum(y,1)
    for b,star in enumerate(STARS):
        row=np.zeros(16,dtype=I)
        row[:10]=10*(1-y)
        row[10+3*b:13+3*b]=5*(h%2)
        if all(row[10:].sum()-row[12+3*b-i]<=row[star[i]] for i in range(3)):
            yield row
        for i,(u,v) in enumerate(EDGES[e] for e in A):
            if h[i]%2==0:
                continue
            for z in [9,10]:
                row=np.zeros(16,dtype=I)
                row[A]=10
                row[[star[u],star[v]]]=10
                row[10+3*b+i]=z
                yield row

def odd(data):
    # F=HDO in its native pair order, labels 0,1 / 2,3 / 4.
    base=np.array([4,6,6,6,6,6,6,4,7,7],dtype=I)
    extra=np.array([0,0,0,40,0,0,40,0,60,60],dtype=I)
    sets=np.array(list(combinations_with_replacement(range(10),6)),dtype=I)
    ns=CUTS[sets].sum(axis=1)
    assert len(sets)==5005
    orders=set()
    for p in permutations(range(5)):
        ix=[EDGES.index(tuple(sorted((p[i],p[j])))) for i,j in EDGES]
        orders.add((tuple(base[ix]),tuple(extra[ix]),tuple(i for i,j in enumerate(ix) if j in (0,3,6))))
    assert len(orders)==30
    survivors=0
    for pattern in PATTERNS[2:]:
        h=np.array(pattern,dtype=I)
        x=np.full(10,2,dtype=I)
        x[A]=h
        x[9]=4
        for b,u,t in sorted(orders):
            e=ns+x-b
            for y in e[np.all(e>=0,axis=1)]:
                survivors+=1
                cert=np.array(list(candidates(h,y)),dtype=I)
                assert cert.min()>=0 and cert.max()<=400 and cert.shape[1]==16
                assert (cert[:,:10].sum(axis=1)>0).all()
                maxima=block_costs(data,h,cert)
                bound=maxima.reshape(-1,3,2).max(axis=2)@(4-h)
                left=cert[:,:10]@(180*y+u+9)
                left-=180*(cert[:,10:].sum(axis=1)+cert[:,t].min(axis=1))
                assert (180*bound+2*S*left).min()<=0
    assert survivors==22
    print(survivors,"odd patterns passed")

if __name__=="__main__":
    data=columns(0,P0)
    columns(1,P1)
    columns(2,tenths([0,1,4,9,16,26,39,54,70,90,100]))
    columns(3,tenths([0,1,4,9,17,26,37,50,69,91,100]))
    odd(data)
