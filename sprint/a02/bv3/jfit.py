from jcheck import *
from jmodel import solve,Shrink,candidate
from vf import fit,D,ROUND_CEILING
import numpy as np

def jfit(path,scale,Ks,margin=5e-6,corrected=False):
    w=json.loads(Path(path).read_text());m=Shrink(w);n=m.n
    old=ref.read(A09/f'certificates/d{n}.json')
    X,Y,cc=kernel(old)
    cut=dyad(.5*(1-float(X[-1]))-1e-5)
    options=[]
    for k in Ks:
        try:
            z,_=solve(m,old,scale,power=k,corrected=corrected)
        except AssertionError:
            continue
        r=candidate(m,m.c,z,margin*.5*z[0]/3)
        p,N=polynomial(r)
        gamma=(1+sum(number(i) for i in r['a']))/N
        T=.5/(1-m.c)
        print('trial',n,k,approx(N),approx(gamma),flush=True)
        options.append((k,z,T,approx(N),approx(gamma)))
    if not options: return
    fit0,est,_=fit(n,[(T,N,k,g) for k,z,T,N,g in options],scale=scale)
    print("mixed optimum",est,"weights",list(map(lambda x:float(Q(x)),fit0['costs'])),flush=True)
    idx=np.argsort([-float(Q(q)) for q in fit0['costs']])
    for i in idx[:3]:
        k,z=options[i][:2]
        row=None
        sc=dyad(scale)
        with TemporaryDirectory() as tmp:
            exe=Path(tmp)/'bv3'
            if (HERE/"bv3").exists(): exe.symlink_to(HERE/"bv3")
            else: compile_checker(exe)
            for frac in (.96,.8,.5,.1,.001):
                r=candidate(m,m.c,z,margin*frac*z[0]/3)
                try:
                    row=cap_joint(r,n,exe,k,sc,cut,cc,corrected)
                    break
                except AssertionError as e:
                    print('retry',k,frac,str(e)[-200:],flush=True)
                    if str(e)=='triangle coefficients':break
            else:
                continue
            if row is None:continue
        return save(r,row,cut,sc,corrected)

def save(r,row,cut,sc,corrected=False):
    n=r["dim"]
    T,N,k,g=row
    f,est,gain=fit(n,[(float(T),approx(N),k,approx(g))],scale=approx(sc))
    print(n,est,gain,'ppm',flush=True)
    f.update(extra=[],prior_counts=False,cap=r,corrected=corrected,power=k,scale=str(sc),cut=str(cut))
    model=angular(f)
    ctx.prec=768
    check_scale(f,model,row)
    den,pairs=radial_joint(f,model,[row])
    u=D(str(float(den.mid())))
    u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
    if not den<arb(ref.rational(str(u))):
        u+=D(1).scaleb(u.adjusted()-13)
    assert 0<den<arb(ref.rational(str(u)))
    f.update(upper=str(u))
    dest=HERE/f'joint/d{n}.json'
    dest.parent.mkdir(exist_ok=True)
    if not dest.exists() or u<D(ref.read(dest)['upper']):
        dest.write_text(json.dumps(f,separators=(',',':'))+'\n')
        print(n,'saved',u,flush=True)
    return
if __name__=='__main__':
    jfit(sys.argv[1],float(sys.argv[2]),list(map(int,sys.argv[3:])) or range(12,25))
