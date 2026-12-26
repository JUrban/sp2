"""Numerical radial refit adapted from a19 weighted_fit.py."""
from variance import *
from fit import rd,kernel,F
from compact_profiles_20261212 import search as compact
from decimal import Decimal as D, ROUND_CEILING
import math
import numpy as np

def radial_lp(n,s,d,margin,models,counts,ratio=None):
    all_knots=np.unique(np.concatenate([x for x,y,a,b,j,t,total in models]))
    tau=np.array([float(t) for t,m,k,v in counts])
    num=np.array([m for t,m,k,v in counts])
    weights=[(k,v) for t,m,k,v in counts]
    edges=s*np.unique(np.r_[1+all_knots,tau])
    ext=len(models)+len(tau)
    sign=(-1.)**np.arange(d+1)
    def rows(x):
        u=abs(x)
        A=compact.lag(n,d,u)
        Fourier=x<s-.01
        A[Fourier]*=-sign
        H=np.zeros((len(x),ext))
        ind=(~Fourier)&(u<2.1*s)
        w=u[ind]/s-1
        for i,(X,Y,a,b,j,t,B) in enumerate(models):
            h=t*np.exp(-np.interp(w,X,Y))
            if j:
                factor=np.where(w>X[j]+1e-10,2*a-b*h,np.where(w<X[j]-1e-10,2-h,np.minimum(2-h,2*a-b*h)))
            else: factor=2-h
            H[ind,i]=np.where(w<X[-1]-1e-10,h*factor/B,0)
        if len(tau):
            for j,(coeffs,V) in enumerate(weights):
                q=(1+w)**(-coeffs) if isinstance(coeffs,int) else 1/(1+sum(a*w**(h+1) for h,a in enumerate(coeffs)))
                H[ind,len(models)+j]=((w+1)<tau[j]-1e-10)*q*(1+V*(1-q))/num[j]
        H[ind]*=np.exp(u[ind]/2)[:,None]
        M=np.c_[A,-H]
        return M/np.max(abs(M),axis=1,keepdims=True)
    limit=4*d+2*n+40
    def grid(k):
        end=np.geomspace(limit,6400,65)
        return np.r_[edges,np.linspace(s,s+4,20*k,endpoint=False),
                     np.linspace(np.sqrt(s+4),np.sqrt(limit),d*k,endpoint=False)**2,end,
                     -np.linspace(0,np.sqrt(limit),d*k,endpoint=False)**2,-end]
    solve=compact.lp(np.ones(d+1+ext),np.r_[sign,np.zeros(ext)],margin,ext)
    grid0=np.unique(np.r_[grid(18),np.linspace(s,s*(1+all_knots[-1]),8501)])
    M=rows(grid0)
    # As in a09/strong/hybrid.py, impose the joint scale limit with an
    # affine lower bound on squared amplitude. Keep the row during exchange.
    budget=np.empty((0,d+1+ext))
    if ratio is not None:
        h=1.03
        budget=np.r_[np.zeros(d+1),[h*h-2*h*q[5] for q in models],ratio][None,:]
    z=solve(np.vstack([rows(grid(4)),-np.eye(d+1+ext)[d],budget]))
    for _ in range(25):
        f=M@z
        take=np.flatnonzero((f[1:-1]>f[:-2])&(f[1:-1]>=f[2:]))+1
        take=take[grid0[take-1]*grid0[take+1]>0]
        x=grid0[take].copy()
        step=(grid0[take+1]-grid0[take-1])/2
        for j in range(4):
            D=rows(np.r_[x-step,x,x+step]).reshape(3,len(x),-1)
            p,m,q=(D@z)/np.linalg.norm(D,axis=2)
            x+=step*np.where(p+q<2*m,np.clip(.5*(p-q)/np.minimum(p+q-2*m,-1e-50),-1.,1.),0.)
            step*=.1
        C=rows(np.r_[x,grid0[take],edges,grid0[[0,-1]]])
        val=C@z
        if val.max()<-margin*.25: return z
        z=solve(np.vstack([C[val>=-margin*.55],budget]))
    raise ValueError('radial exchange failed')

def fit(n,caps,amp=None,degree=None,dilation=1.,margin=None,scale=None):
    old=ref.read(A09/f'certificates/d{n}.json')
    r={k:old[k] for k in ('knots','phi','gegenbauer','between','long','split') if k in old}
    X,Y,c=[np.array(list(map(float,q))) for q in kernel(old)]
    B=sum(c)
    linear=float(F(old['between'][0]))
    diagonal=sum(rd.floats(old['long']))/B
    amplitudes=np.array([amp] if amp else [float(F(old['amplitude']))]+list(1+np.arange(-.01,.1,.002)))
    models=[(X,Y,linear,diagonal,old['split'],a,B) for a in amplitudes]
    degree=degree or len(old['laguerre'])-1
    s=float(F(old['s0']))*dilation
    margin=margin or old['margin']
    ratio=None if scale is None else [scale*(B/m)**2 for t,m,k,v in caps]
    z=radial_lp(n,s,degree,margin,models,caps,ratio)
    weights=z[degree+1:degree+1+len(models)]
    a=amplitudes@weights/weights.sum()
    print('amplitude',a,flush=True)
    H0=sum((-1)**i*p for i,p in enumerate(z[:degree+1]))
    est=sum(z)*(s/8)**(n/2)/math.gamma(1+n/2)/H0
    w=dict(old, s0=str(F(s)),margin=margin,amplitude=str(F(a)), C=str(F(weights.sum())),
           laguerre=[str(F(p)) for p in z[:degree+1]],
           costs=[str(F(p)) for p in z[degree+1+len(models):]])
    return w,est,(1-est/float(old['upper']))*1e6


def promote(n,rows,amp=None):
    constraints=[r[:4] for r in rows]
    w,est,gain=fit(n,[(float(t),float(m),k,approx(v)) for t,m,k,v in constraints],amp)
    print(n,est,gain,'ppm',list(map(lambda x:float(F(x)),w['costs'])),flush=True)
    dest=HERE/f'variance/d{n}.json'
    if gain<=0 or (dest.exists() and est>=float(ref.read(dest)['upper'])): return
    model=angular(w)
    ctx.prec=768
    den,pairs=radial(w,model,constraints)
    u=D(str(float(den.mid())))
    u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
    if not den<arb(ref.rational(str(u))):
        u+=D(1).scaleb(u.adjusted()-13)
    assert 0<den<arb(ref.rational(str(u)))
    w.update(extra=[],upper=str(u),caps=[r[4] for r in rows],prior_counts=False,coeffs=[r[2] for r in rows])
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(json.dumps(w,separators=(',',':'))+'\n')
    print(n,'saved',u,flush=True)

def single(path,coeff):
    w=json.loads(Path(path).read_text())
    if 'caps' in w:w=w["caps"][0]
    n=w['dim']
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        if (HERE/"bv3").exists(): exe.symlink_to(HERE/"bv3")
        else: compile_checker(exe)
        row=cap(w,n,exe,coeff)
        promote(n,[(*row,w)])
if __name__=="__main__":
    single(sys.argv[1],list(map(int,sys.argv[2:])))
