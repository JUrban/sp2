"""Refit the a09 radial inequality with the improved neighbor bounds."""
from pathlib import Path
import sys
import numpy as np
import math
import json
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
A09=HERE.parent
sys.path.insert(0,str(HERE.parent))
import radial as rd
from replay import kernel,Q,angular,radial,ref,counts,ctx,arb

def fit(n,caps,amp=None):
    old=ref.read(HERE.parent/f'certificates/d{n}.json')
    from mixture import radial_lp
    X,Y,c=[np.array(list(map(float,q))) for q in kernel(old)]
    B=sum(c)
    linear=float(F(old['between'][0]))
    diagonal=sum(rd.floats(old['long']))/B
    amplitudes=np.array([amp] if amp else [float(F(old['amplitude']))]+list(1+np.r_[np.linspace(0,.02,21),np.linspace(.022,.08,30),.1,.14]))
    models=[(X,Y,linear,diagonal,old['split'],a,B) for a in amplitudes]
    degree=len(old['laguerre'])-1
    s=float(F(old['s0']))
    z=radial_lp(n,s,degree,old['margin'],models,caps)
    weights=z[degree+1:degree+1+len(models)]
    a=amplitudes@weights/weights.sum()
    print('amplitude',a,flush=True)
    H0=sum((-1)**i*p for i,p in enumerate(z[:degree+1]))
    est=sum(z)*(s/8)**(n/2)/math.gamma(1+n/2)/H0
    w=dict(old, amplitude=str(F(a)), C=str(F(weights.sum())),
           laguerre=[str(F(p)) for p in z[:degree+1]],
           costs=[str(F(p)) for p in z[degree+1+len(models):]])
    return w,est,(1-est/float(old['upper']))*1e6

def run(n,files,prior=False,amp=None):
    from strong_verifier import cap
    from decimal import Decimal as D, ROUND_CEILING
    caps=[json.loads(Path(f).read_text()) for f in files]
    constraints=sorted([cap(q,n,HERE/'bv3') for q in caps]+(counts(n) if prior else []))
    save(n,caps,constraints,amp,prior)

def save(n,caps,constraints,amp=None,prior=False,shells=None,alpha=None):
    from decimal import Decimal as D, ROUND_CEILING
    w,est,gain=fit(n,[(t,float(m.p)/float(m.q)) for t,m in constraints],amp)
    print(n,est,gain,'ppm',list(map(lambda x:float(F(x)),w['costs'])),flush=True)
    dest=HERE/f'certificates/d{n}.json'
    if gain<=0 or (dest.exists() and est>=float(ref.read(dest)['upper'])): return
    if alpha is not None:
        from certificate import coupled_weights
        coupled_weights(w["costs"],shells,constraints,alpha)
    model=angular(w)
    ctx.prec=768
    den,pairs=radial(w,model,constraints)
    u=D(str(float(den.mid())))
    u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
    if not den<arb(ref.rational(str(u))):
        u+=D(1).scaleb(u.adjusted()-13)
    assert 0<den<arb(ref.rational(str(u)))
    w.update(extra=[],upper=str(u),caps=caps,prior_counts=prior)
    if shells is not None: w['shells']=shells
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(json.dumps(w,separators=(',',':'))+'\n')
    print(n,'saved',u,flush=True)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int)
    parser.add_argument('files',nargs='+')
    parser.add_argument('--prior',action='store_true')
    parser.add_argument('--amp',type=float)
    run(**vars(parser.parse_args()))
