"""Refit the radial LP with a19 variance terms for each power-weighted cap."""
import sys,json,argparse
from pathlib import Path
from decimal import Decimal as D, ROUND_CEILING
from strong_verifier import HERE, bases, variance, angular, ref, ctx, arb
from certificate import dyad, polynomial, Q
import fit
sys.path.insert(0,str(HERE.parents[1]/'a19/bv3'))
import weighted_fit as wf
import numpy as np


def data(n,h,k):
    # These are prospective allowances for discovery. The full replay must
    # additionally certify the Gram blocks and all pair and triple conditions.
    if 'base' in h or 'source' in h:
        assert k==0
        cap=h.get('base') or json.loads(bases(n)[h['source']].read_text())
        obj=1+Q(h['scale'])*(polynomial(dict(cap,a=[]))[1]-1)+sum(map(Q,h['harmonics']))
    else:
        cap=h
        obj=polynomial(h)[1]
    T=1/(2*(1-dyad(float.fromhex(cap['s0_hex']))))
    return T,Q((10**6*obj).ceil(),10**6),k


def run(n,shift,extra=(),corrected=None):
    path=HERE/f'certificates/d{n}.json'
    prev=json.loads(path.read_text())
    records=prev['caps'][:]
    powers=prev.get('powers',[0]*len(records))[:]
    for k,file in extra:
        records.append(json.loads(Path(file).read_text()))
        powers.append(int(k))
    if corrected:
        from weighted import weighted_pair
        assert len(corrected)==sum(k>0 for k in powers)
        km=iter(corrected)
        powers=[next(km) if k else 0 for k in powers]
        for k,h in zip(powers,records):
            if k:
                weighted_pair(h,k,True,Q(shift))
    meta=dict(caps=records,powers=powers,correction=True,tangent='1',
              self_shift=str(Q(shift)),discard_diagonal=not bool(corrected),prior_counts=False,extra=[])
    rows=sorted(variance([data(n,h,k) for h,k in zip(records,powers)],meta))
    caps=[(float(t),float(m),k) for t,m,k,g in rows]
    gamma=np.array([float(g) for t,m,k,g in rows])
    w,est,gain=wf.fit(n,caps,gamma=gamma)
    print(n,est,gain,'ppm',list(map(lambda x:float(Q(x)),w['costs'])),flush=True)
    if est>=float(prev['upper']): return
    w.update(meta)
    model=angular(w)
    ctx.prec=768
    den,pairs=wf.radial(w,model,rows)
    u=D(str(float(den.mid())))
    u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
    if not den<arb(ref.rational(str(u))):
        u+=D(1).scaleb(u.adjusted()-13)
    assert 0<den<arb(ref.rational(str(u)))
    if u>=D(prev['upper']): return
    w.update(upper=str(u))
    path.write_text(json.dumps(w,separators=(',',':'))+'\n')
    print(n,'saved',u,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int)
    p.add_argument('shift')
    p.add_argument('--extra',nargs=2,action='append',default=[],metavar=('K','CAPFILE'))
    p.add_argument('--corrected',nargs='+',type=int)
    run(**vars(p.parse_args()))
