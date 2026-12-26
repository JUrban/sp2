"""Refit the Laguerre degree, amplitude and scale with fixed harmonic data."""
from jfit import *

def refit(n,options,source=None):
    f0=json.loads(Path(source or HERE/f'joint/d{n}.json').read_text())
    if 'pooled' in f0:
        from poolopt import optimize,promote
        from vf import F
        rows=f0['pooled']
        for d,dilation,margin in options:
            try:
                f=optimize([w['cap'] for w in rows],[w['power'] for w in rows],
                           masses=[float(F(w['mass'])) for w in rows],
                           d=d,dilation=dilation,margin=margin,
                           h0=float(F(f0['amplitude'])),mixed_band=f0.get('mixed_band',False))
                promote(f)
            except (ValueError,AssertionError) as e:
                print(n,'reject',d,dilation,margin,str(e)[:150],flush=True)
        return
    r=f0['cap']
    k=f0['power']
    sc,cut=map(Q,(f0['scale'],f0['cut']))
    corrected=f0.get('corrected',False)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        if (HERE/"bv3").exists(): exe.symlink_to(HERE/"bv3")
        else: compile_checker(exe)
        row=cap_joint(r,n,exe,k,sc,cut,kernel(f0)[-1],corrected)
    T,N,k,g=row
    model=angular(f0)
    ctx.prec=768
    best=float(f0['upper'])
    for degree,dilation,margin in options:
        try:
            f,est,gain=fit(n,[(float(T),approx(N),k,approx(g))],degree=degree,dilation=dilation,margin=margin,scale=approx(sc))
            print(n,degree,dilation,margin,'est',est,flush=True)
            if est>=best:continue
            f.update(extra=[],prior_counts=False,cap=r,corrected=corrected,power=k,scale=str(sc),cut=str(cut))
            assert kernel(f)==kernel(f0)
            check_scale(f,model,row)
            den,pairs=radial_joint(f,model,[row])
            u=D(str(float(den.mid())))
            u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
            if not den<arb(ref.rational(str(u))):
                u+=D(1).scaleb(u.adjusted()-13)
            assert 0<den<arb(ref.rational(str(u)))
            f.update(upper=str(u))
            dest=HERE/f'joint/d{n}.json'
            if not dest.exists() or u<D(ref.read(dest)['upper']):
                dest.write_text(json.dumps(f,separators=(',',':'))+'\n')
                best=float(u)
                print(n,'saved',u,flush=True)
        except (ValueError,AssertionError) as e:
            print(n,'reject',degree,dilation,margin,str(e)[:150],flush=True)

if __name__=="__main__":
    refit(int(sys.argv[1]),[(d,r,m) for d in [121,131,141] for r in [1.,1.02,.98] for m in [4e-9,1.1e-8]])
