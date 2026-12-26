"""Combine coupled steps with independently weighted wide shells."""
from fit import *
from power import weighted_caps
import power
from decimal import Decimal as D, ROUND_CEILING
from certificate import coupled_weights,dyad
from compact_profiles_20261212 import search as compact
from strong_verifier import compact as check_compact
from tempfile import TemporaryDirectory
import argparse

# Adapted from a19/bv3/weighted_fit.py with conditional step charges.
def radial_lp(n,s,d,margin,models,counts,mix,ratio=None):
    all_knots=np.unique(np.concatenate([x for x,y,a,b,j,t,total in models]))
    tau=np.array([float(t) for t,m,k,g in counts])
    num=np.array([m for t,m,k,g in counts])
    powers=np.array([k for t,m,k,g in counts])
    gamma=np.array([g for t,m,k,g in counts])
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
            q=(1+w[:,None])**(-powers)
            H[ind,len(models):]=(((w[:,None]+1)<tau-1e-10)*q*(1+gamma*(1-q))/num)@mix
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
    budget=np.zeros((0,d+1+ext))
    if ratio is not None:
        # Lower bound the squared mean amplitude by its tangent.
        h=1.018
        vec=np.r_[np.zeros(d+1),[h*h-2*h*q[5] for q in models],np.zeros(len(tau))]
        vec[-len(ratio):]=ratio
        budget=vec[None,:]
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

def fit_hybrid(n,caps,mix,amp=None,joint=None,degree=None,shift=1.,margin=None):
    old=ref.read(A09/f'certificates/d{n}.json')
    r={k:old[k] for k in ('knots','phi','gegenbauer','between','long','split') if k in old}
    X,Y,c=[np.array(list(map(float,q))) for q in kernel(old)]
    B=sum(c)
    linear=float(F(old['between'][0]))
    diagonal=sum(rd.floats(old['long']))/B
    amplitudes=np.array([amp] if amp else [float(F(old['amplitude']))]+list(1+np.arange(-.03,.095,.001)))
    models=[(X,Y,linear,diagonal,old['split'],a,B) for a in amplitudes]
    degree=degree or len(old['laguerre'])-1
    s=float(F(old['s0']))*shift
    old['s0']=str(F(s))
    if margin: old['margin']=margin
    ratio=None
    if joint and any(joint):
        ratio=[float(Q(j['scale']))*(B/x[1])**2 if j else 0 for j,x in zip(joint,caps[-len(joint):])]
    z=radial_lp(n,s,degree,old['margin'],models,caps,mix,ratio)
    weights=z[degree+1:degree+1+len(models)]
    a=amplitudes@weights/weights.sum()
    print('amplitude',a,flush=True)
    H0=sum((-1)**i*p for i,p in enumerate(z[:degree+1]))
    est=sum(z)*(s/8)**(n/2)/math.gamma(1+n/2)/H0
    w=dict(old, amplitude=str(F(a)), C=str(F(weights.sum())),
           laguerre=[str(F(p)) for p in z[:degree+1]],
           costs=[str(F(p)) for p in z[degree+1+len(models):]])
    return w,est,(1-est/float(old['upper']))*1e6


def combine(n,source,rows,**fit_options):
    data=json.loads(Path(source).read_text())
    assert data['n']==n and 'shells' in data
    shells,caps=data['shells'],data['caps']
    alpha=[]
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        exe.symlink_to(HERE/'bv3')
        ordinary=check_compact(caps,shells,n,exe,alpha)
        extra=weighted_caps(rows,n,exe,kernel(ref.read(A09/f'certificates/d{n}.json'))[-1])
    guards=[(t,m,0,Q(0)) for t,m in ordinary]+extra
    num=[m for t,m,k,g in guards]
    mix=np.eye(len(num))
    for i,a in enumerate(alpha):
        if a:
            j=shells[i]['inner']
            x=a*num[j]/(num[i]+a*num[j])
            mix[j,i]=float(x)
            mix[i,i]=1-float(x)
    w,est,gain=fit_hybrid(n,[(t,float(m),k,float(g)) for t,m,k,g in guards],mix,joint=[entry.get("joint") for entry in rows],**fit_options)
    amount=list(map(Q,w['costs']))
    paid=amount.copy()
    for i,a in enumerate(alpha):
        if a:
            j=shells[i]['inner']
            x=a*num[j]/(num[i]+a*num[j])
            paid[j]+=x*amount[i]
            paid[i]-=x*amount[i]
    w['costs']=list(map(str,paid))
    assert sum(paid)==sum(amount)
    print(n,est,gain,'ppm','ordinary',float(sum(amount[:len(shells)])),'power',[float(v) for v in amount[len(shells):]],flush=True)
    dest=HERE/f'certificates/d{n}.json'
    if est>=float(ref.read(dest)['upper']): return
    coupled_weights(w['costs'][:len(shells)],shells,ordinary,alpha)
    model=angular(w)
    ctx.prec=768
    w.update(weighted=rows)
    den,pairs=power.radial(w,model,guards)
    u=D(str(float(den.mid())))
    u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
    if not den<arb(ref.rational(str(u))):
        u+=D(1).scaleb(u.adjusted()-13)
    assert 0<den<arb(ref.rational(str(u)))
    w.update(extra=[],upper=str(u),caps=caps,prior_counts=False,shells=shells,weighted=rows)
    if u<D(ref.read(dest)['upper']):
        dest.write_text(json.dumps(w,separators=(',',':'))+'\n')
        print(n,'saved',u,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('files',nargs='+')
    p.add_argument('--source')
    p.add_argument('--degree',type=int)
    p.add_argument('--shift',type=float,default=1.)
    p.add_argument('--margin',type=float)
    opt=p.parse_args()
    rows=[]
    for f in opt.files:
        w=json.loads(Path(f).read_text())
        if 'weighted' in w:
            rows.extend(w['weighted'])
        else:
            assert len(w['powers'])==len(w['caps'])
            rows.extend(dict(cap=c,power=k,variance=True) for c,k in zip(w['caps'],w['powers']) if k>0)
    combine(opt.n,opt.source or HERE/f'certificates/d{opt.n}.json',rows,degree=opt.degree,shift=opt.shift,margin=opt.margin)
