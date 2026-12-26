"""Numerical fit of a new angular kernel. Proof by replay.py."""
import argparse, sys, json, math, time
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from angular import ROOT, model, check, floats, ref, data, codes
from nested_counts_37_20261225.search import solve
from decimal import Decimal as D, ROUND_CEILING
from flint import fmpq as Q, arb, ctx
from verify import radial

HERE=Path(__file__).resolve().parent
def fit(n,r,amp=None,s=None,degree=None,margin=None,**misc):
    k,prior,row=data(n)
    old=ref.read(ROOT/f"bounds/certificates/d{n}.json")
    X,Y,c=(floats(r.get(key,k[key])) for key in ("knots","phi","gegenbauer"))
    amp=amp or float(F(old['amplitude']))
    s=s or float(F(old['s0']))
    degree=degree or len(old['laguerre'])-1
    margin=margin or old['margin']
    extra=old.get('extra',[])
    a=float(F(r["between"][0])); b=sum(floats(r["long"]))/sum(c)
    cut=X[r['split']]
    if 'first' in r:
        aa=float(F(r["middle_cross"][0])); bb=sum(floats(r["middle"]))/sum(c)
        first=X[r["first"]]
    def cap(v):
        h=amp*np.exp(-np.interp(v-1,X,Y))
        factor=np.where(v-1>cut+1e-10,2*a-b*h,np.where(v-1<cut-1e-10,2-h,np.minimum(2-h,2*a-b*h)))
        if 'first' in r:
            x=v-1
            factor=np.minimum.reduce([np.where(x<=first+1e-10,2-h,np.inf),
                np.where((x>=first-1e-10)&(x<=cut+1e-10),2*aa-bb*h,np.inf),
                np.where(x>=cut-1e-10,2*a-b*h,np.inf)])
        return np.where(v-1>=X[-1]-1e-10,0,h*factor/sum(c))
    counts=codes(n,False,extra)
    z=solve(n,s,cap,X,[float(t) for t,_ in counts],[m for _,m in counts],d=degree,margin=margin)
    est=sum(z)*(s/8)**(n/2)/math.gamma(1+n/2)/sum(z[i]*(-1)**i for i in range(degree+1))
    terms=[str(F(x)) for x in z]
    w=dict(amplitude=str(F(amp)),s0=str(F(s)),C=terms[degree+1],laguerre=terms[:degree+1],
           costs=terms[degree+2:],margin=margin,extra=extra,**r)
    w["n"]=n
    return w,est

def radial_check(w):
    n=w['n']; k,_,_=data(n)
    assert "first" not in w
    X,Y,c=[list(map(Q,w.get(s,k[s]))) for s in ('knots','phi','gegenbauer')]
    ctx.prec=768
    ab=(Q(w["between"][0]),sum(map(Q,w["long"]))/sum(c))
    model=(X,Y,w["split"],ab,sum(c),None)
    den,count=radial(w,model,codes(n,False,w.get('extra',[])))
    u=D(str(float(den.mid())))
    u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
    if not den < arb(ref.rational(str(u))):
        u += D(1).scaleb(u.adjusted()-13)
    assert 0<den<arb(ref.rational(str(u)))
    w['upper']=str(u)
    return u

def run(n,j=29,m=.025,r=None,**kwargs):
    then=time.time()
    old=ref.read(ROOT/f"bounds/certificates/d{n}.json")
    best=D(old['upper'])
    dest=HERE/f'certificates/d{n}.json'
    if dest.exists(): best=min(best,D(ref.read(dest)['upper']))
    r=r or model(n,j,m=m)
    w,est=fit(n,r,**kwargs)
    gain=(1-est/float(old['upper']))*1e6
    print(n,j,m,'gain',round(gain,4),'ppm','time',round(time.time()-then,2),flush=True)
    if est<float(best):
        u=radial_check(w)
        if u<best:
            from replay import angular
            boxes=angular(w)[-1]
            dest.parent.mkdir(exist_ok=True)
            dest.write_text(json.dumps(w,indent=2)+'\n')
            print(n,j,'SAVED',u,boxes,'boxes',round(time.time()-then,2),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dims',type=int,nargs='+')
    p.add_argument('-j',type=int,default=29)
    p.add_argument('-m',type=float,default=.025)
    p.add_argument('--amp',type=float)
    p.add_argument('--degree',type=int)
    p.add_argument('--margin',type=float)
    args=vars(p.parse_args())
    for n in args.pop('dims'):
        try:
            run(n,**args)
        except Exception as e: print(n,repr(e),flush=True)
