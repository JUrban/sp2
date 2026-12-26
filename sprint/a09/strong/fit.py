"""Refit the a09 radial inequality with the improved neighbor bounds."""
from pathlib import Path
import sys
import json
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import radial as rd
from replay import Q,angular,radial,ref,counts,ctx,arb

def fit(n,caps,amp=None):
    old=ref.read(HERE.parent/f'certificates/d{n}.json')
    r={k:old[k] for k in ('knots','phi','gegenbauer','between','long','split') if k in old}
    rd.codes=lambda n,replay,extra:caps
    w,est=rd.fit(n,r,amp=amp or float(F(old['amplitude'])),s=float(F(old['s0'])),degree=len(old['laguerre'])-1,margin=old['margin'])
    return w,est,(1-est/float(old['upper']))*1e6

def run(n,files,prior=False,amp=None):
    from strong_verifier import cap
    from decimal import Decimal as D, ROUND_CEILING
    caps=[json.loads(Path(f).read_text()) for f in files]
    constraints=sorted([cap(q,n,HERE/'bv3') for q in caps]+(counts(n) if prior else []))
    w,est,gain=fit(n,[(t,float(m.p)/float(m.q)) for t,m in constraints],amp)
    print(n,est,gain,'ppm',list(map(lambda x:float(F(x)),w['costs'])),flush=True)
    dest=HERE/f'certificates/d{n}.json'
    if gain<=0 or (dest.exists() and est>=float(ref.read(dest)['upper'])): return
    model=angular(w)
    ctx.prec=768
    den,pairs=radial(w,model,constraints)
    u=D(str(float(den.mid())))
    u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
    if not den<arb(ref.rational(str(u))):
        u+=D(1).scaleb(u.adjusted()-13)
    assert 0<den<arb(ref.rational(str(u)))
    w.update(upper=str(u),caps=caps,prior_counts=prior)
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
