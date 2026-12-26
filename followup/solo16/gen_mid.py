"""Generate a candidate preserving the original short-edge price exactly."""
import argparse
from midpoint import Cone,makebins
from check_mid import Q,source,cap_data,cap_signs,number,approx,dyad,endpoint,size
import json
from pathlib import Path
import numpy as np

def generate(args):
    base=source()
    h=Q(round(1e6*args.h),10**6)
    edges,fees,counts=makebins(float(h),args.step,args.fraction,args.lo,args.hi)
    xs=[Q(round(1e6*x),10**6) for x in edges]
    K=[size(L,h) for L in xs[:-1]]
    fees=[Q(int(10**12*b*old/new),10**12) for b,old,new in zip(fees,counts,K)]
    bins=edges,np.array(list(map(float,fees))),np.array(K)
    print("nonzero fees",sum(x>0 for x in fees),"of",len(fees),flush=True)
    total=Q(0)
    caps=[]
    for i,ref in enumerate(base['weighted']):
        cap,k,lam=ref['cap'],ref['power'],Q(ref['self_shift'])
        b=list(map(number,cap['a']))
        oldN,oldA=cap_data(cap,k,lam,Q(1),b)[-2:]
        oldN=Q((oldN*10**6).ceil(),10**6)
        oldM=Q(ref['tangent'])*oldN
        oldAlpha=Q(base['costs'][i])/oldM**2
        q=Cone(ref,hd=args.degree)
        z,col=q.minimize(bins,approx(h),args.margin,args.penalty,verbose=True)
        a=[dyad(max(t,0.)) for t in z[1:]]
        scale=dyad(z[0])
        b+=[Q(0)]*(len(a)-len(b))
        def trial(beta):
            s=1+beta*(scale-1)
            aa=[x+beta*(y-x) for x,y in zip(b,a,strict=True)]
            p,f,c,T,N,A=cap_data(cap,k,lam,s,aa)
            signs=cap_signs(p,f,c,T,k,h,xs,fees)
            alpha=oldAlpha*oldA/A
            M=(N+(2*oldM-oldN)*A/oldA)/2
            print('Pass weight',beta,signs,'price',approx(alpha*M*M),flush=True)
            return dict(source=i,a=list(map(str,aa)),scale=str(s),M=str(M),alpha=str(alpha)),alpha*M*M
        lower,upper=0,1024
        value=None
        step=upper
        for it in range(11):
            try:
                value=trial(Q(step,1024))
                lower=step
                if step==1024:break
            except AssertionError as issue:
                print('Failed weight',step,'out of 1024',issue,flush=True)
                upper=step
            if upper-lower<2:break
            step=(lower+upper)//2
        row,cost=value or trial(Q(0))
        caps.append(row)
        total+=cost
    bound=endpoint(Q(base['s0']),list(map(Q,base['laguerre'])),total)
    U=Q((bound*10**15).floor()+1,10**15)
    print('Candidate',approx(U),flush=True)
    trim=Q(round(1e12*args.trim),10**12)
    fees=[max(Q(0),b-trim) for b in fees]
    witness=dict(h=str(h),edges=list(map(str,xs)),fees=list(map(str,fees)),caps=caps,
            s0=base['s0'],laguerre=base['laguerre'],upper=str(U))
    args.out.write_text(json.dumps(witness,sort_keys=True,indent=2)+'\n')

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--h',type=float,default=.008)
    p.add_argument('--step',type=float,default=.01)
    p.add_argument('--fraction',type=float,default=.8)
    p.add_argument('--lo',type=float,default=1.575)
    p.add_argument('--hi',type=float,default=3.625)
    p.add_argument('--margin',type=float,default=3e-6)
    p.add_argument('--trim',type=float,default=0.)
    p.add_argument('--penalty',type=float,default=0.)
    p.add_argument('--degree',type=int,default=36)
    generate(p.parse_args())
