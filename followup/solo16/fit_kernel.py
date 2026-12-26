"""Fit harmonics and a maximum safe diagonal shift on an exported kernel."""
from midpoint import Cone, cheb
from check_mid import HERE, Q, number, dyad, approx, positive, cap_data, cap_signs, polynomial
from pricing import load
from pathlib import Path
import numpy as np
import json
import argparse

def maxshift(cap,den=10**6):
    c=dyad(float.fromhex(cap['s0_hex']))
    p,n,a=polynomial(cap,True)
    b=polynomial(cap,True,Q(1))[2]-a
    x=np.linspace(-1,approx(c),20001)
    L=cheb(a,-1,approx(c))(x)
    R=cheb(b,-1,approx(c))(x)
    top=int(den*min(1.0,(-L[R<0]/R[R<0]).min(initial=1.)))
    high=min(top+2,den+1)
    low=0
    while low+1<high:
        j=(high+low)//2
        try:positive(a+b*Q(j,den),Q(-1),c);low=j
        except AssertionError:high=j
    return Q(low,den)

def fit(cap,k,table,degree=42,margin=8e-6,penalty=0,shift=None,check=True):
    h=Q(table['h'])
    xs=list(map(Q,table['edges']))
    fees=list(map(Q,table['fees']))
    bins=(np.array(list(map(approx,xs))),np.array(list(map(approx,fees))),None)
    if shift is None:shift=maxshift(cap)
    d=max(degree,2*cap['d_bv'])
    print('shift',approx(shift),'power',k,'degree',d,flush=True)
    ref=dict(cap=cap,power=k,self_shift=str(shift),tangent="1")
    from edge_tensor import BoundaryCone
    cone=BoundaryCone(ref,hd=d)
    z,c=cone.minimize(bins,approx(h),margin,penalty)
    s=dyad(z[0])
    a=[dyad(max(t,0.)) for t in z[1:]]
    p,f,cc,T,N,A=cap_data(cap,k,shift,s,a)
    if check:print('Signs PASS',cap_signs(p,f,cc,T,k,h,xs,fees),flush=True)
    print('Cap',approx(cc),'N',approx(N),'gamma',approx(A/N),'shift',approx(shift),flush=True)
    return dict(ref,a=list(map(str,a)),scale=str(s)),c

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cap',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('k',type=int)
    p.add_argument('--prices',type=Path,default=HERE/'mid-fine.json')
    p.add_argument('--degree',type=int,default=42)
    p.add_argument('--margin',type=float,default=8e-6)
    p.add_argument('--penalty',type=float,default=0.)
    p.add_argument('--shift',type=Q)
    p.add_argument('--estimate',action='store_true')
    a=p.parse_args()
    row,_=fit(load(a.cap),a.k,load(a.prices),a.degree,a.margin,a.penalty,a.shift,not a.estimate)
    a.out.write_text(json.dumps(dict(caps=[row]),separators=(',',':'))+'\n')
