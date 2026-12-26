"""Find a vector shift and limit its step by exact triangle coefficients."""
from vector import Vector
from check_mid import HERE,Q,dyad,approx,positive,source,cap_data,vector_data
from pricing import load
from layer_sign import signs
from pathlib import Path
import numpy as np
from math import comb,isqrt
from flint import fmpz_mat as Mat, fmpz as Z
from triangle import transform,corrected_matrix
import json

def tensor(p,f,k,T):
    # Same transform as the primary sign checker, here used to get a step size.
    deg=max(p.degree(),f.degree())
    m=3*deg+4*k
    D=4*deg+6*k
    A=corrected_matrix(p,f,k)
    L=Mat([[comb(j,i) for j in range(m+1)] for i in range(m+1)])
    M=L*A*L.transpose()
    den=Z(2**16)
    num=Z(isqrt(int(T.p*den*den//T.q))+1)-den
    powers=[num**i*den**(D-i) for i in range(D+1)]
    C=Mat(D+1,m+1)
    for i in range(m+1):
        for j in range(min(m,D-i)+1):
            C[i+j,i]=M[i,j]*powers[i+j]
    return (transform(D)*C*transform(m).transpose()).entries()

def new_coords(model,values):
    w=list(map(dyad,model.L@values))
    return [sum(model.S[i,j]*t for i,t in enumerate(w)) for j in range(len(model.Y))]

def boost(row,h,xs,mode='sample'):
    v=Vector(row)
    cap=v.ref['cap'];k=v.k
    b=v.trial(approx(h),mode=mode)
    if b is None: return
    original=[Q(v.ref['self_shift'])*g(1) for g in v.Y]
    new=new_coords(v,b)
    init=cap_data(cap,k,Q(v.ref['self_shift']),v.scale,v.a)
    p,f,c,T,N,A=init
    trialrow=dict(row,vector=list(map(str,new)))
    f1=vector_data(trialrow,cap,v.scale,v.a,*init)[1]
    theta=(1-(1+h)**-k)/2
    def allowed(t):
        shifted=f+t*(f1-f)
        try:
            positive(shifted,Q(-1),c)
            positive(theta*shifted-p,1-xs[-1]/2,1-xs[0]/2)
            return True
        except AssertionError:return False
    top=1.
    if not allowed(Q(1)):
        lo,hi=0,10000
        while hi-lo>1:
            mid=(hi+lo)//2
            if allowed(Q(mid,10000)):lo=mid
            else: hi=mid
        top=lo/10000
    mat=tensor(p,f1,k,T)
    limit=1.
    if max(mat)>=0:
        ref=tensor(p,f,k,T)
        assert max(ref)<0
        for a,b in zip(ref,mat,strict=True):
            if b>=0:
                u=-a*f1.denom()
                limit=min(limit,approx(Q(u,u+b*f.denom())))
    t=Q(int(min(limit,top)*999999),10**6)
    coords=[u+t*(q-u) for u,q in zip(original,new)]
    trialrow['vector']=list(map(str,coords))
    p,f,c,T,N,A,J=vector_data(trialrow,cap,v.scale,v.a,*init)
    print('chosen',v.c,'sign',round(top,5),'tensor',round(limit,6),'γ',round(approx(A/N),6),
          'J/N',round(approx(J/N),5),flush=True)
    return trialrow['vector'],(v.a,p,f,k,T)

def main(path,out,mode,index):
    w=load(path)
    caps=w['caps']
    h=Q(w['h'])
    xs=list(map(Q,w['edges']))
    cache={}
    rows=[]
    for row in caps:
        key=tuple(row['a']),row['scale']
        if key not in cache:
            cache[key]=None
            if index is None or index==len(cache)-1:
                cache[key]=boost(row,h,xs,mode)
        if cache[key] is not None:
            v,data=cache[key]
            if 'layer' in row:
                try: signs(row['layer'],*data)
                except AssertionError:
                    print('staying scalar on',float(data[-1]),float(Q(row['layer']['B'])),flush=True)
                    rows.append(row)
                    continue
            row=dict(row,vector=v)
        rows.append(row)
    w['caps']=rows
    out.write_text(json.dumps(w,separators=(',',':'),sort_keys=True)+'\n')

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--mode',default='sample')
    p.add_argument('--index',type=int)
    args=p.parse_args()
    main(**vars(args))
