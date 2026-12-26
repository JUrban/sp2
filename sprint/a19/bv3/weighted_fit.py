"""Refit exact certificates with power-weighted BV3 allowances.

The numerical exchange code is adapted from sprint/a09/mixture.py.
"""
from fit import A09,HERE,rd,kernel,F,Q,angular,ref,ctx,arb
from compact_profiles_20261212 import search as compact
from weighted import radial,augment
from strong_verifier import cap
from certificate import dyad,number,polynomial,X,positive
from export import encode
from shrink import Shrink
from decimal import Decimal as D, ROUND_CEILING
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse,copy,json,math
import numpy as np


def radial_lp(n,s,d,margin,models,counts,gamma=0,tangent=1):
    all_knots=np.unique(np.concatenate([x for x,y,a,b,j,t,total in models]))
    tau=np.array([float(t) for t,m,k in counts])
    num=np.array([m for t,m,k in counts])
    powers=np.array([k for t,m,k in counts])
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
            H[ind,len(models):]=((w[:,None]+1)<tau-1e-10)*q*(2*tangent-1+gamma*(1-q))/(tangent**2*num)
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
    z=solve(np.vstack([rows(grid(4)),-np.eye(d+1+ext)[d]]))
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
        z=solve(C[val>=-margin*.55])
    raise ValueError('radial exchange failed')

def fit(n,caps,amp=None,gamma=0,tangent=1):
    old=ref.read(A09/f'certificates/d{n}.json')
    r={k:old[k] for k in ('knots','phi','gegenbauer','between','long','split') if k in old}
    X,Y,c=[np.array(list(map(float,q))) for q in kernel(old)]
    B=sum(c)
    linear=float(F(old['between'][0]))
    diagonal=sum(rd.floats(old['long']))/B
    amplitudes=np.array([amp] if amp else [float(F(old['amplitude']))]+list(1+np.r_[np.arange(0,.062,.002),np.arange(.062,.101,.006)]))
    models=[(X,Y,linear,diagonal,old['split'],a,B) for a in amplitudes]
    degree=len(old['laguerre'])-1
    s=float(F(old['s0']))
    z=radial_lp(n,s,degree,old['margin'],models,caps,gamma,tangent)
    weights=z[degree+1:degree+1+len(models)]
    a=amplitudes@weights/weights.sum()
    print('amplitude',a,flush=True)
    H0=sum((-1)**i*p for i,p in enumerate(z[:degree+1]))
    est=sum(z)*(s/8)**(n/2)/math.gamma(1+n/2)/H0
    w=dict(old, amplitude=str(F(a)), C=str(F(weights.sum())),
           laguerre=[str(F(p)) for p in z[:degree+1]],
           costs=[str(F(p)) for p in z[degree+1+len(models):]])
    return w,est,(1-est/float(old['upper']))*1e6


def promote(n,rows,amp=None,tangent=None,shift=Q(0)):
    constraints=[r[:3] for r in rows]
    caps=[(float(t),float(m),k) for t,m,k in constraints]
    if tangent is not None:
        constraints=augment(constraints,[r[3] for r in rows],shift)
        gamma=np.array([float(r[-1]) for r in constraints])
        if tangent=='auto':
            assert len(caps)==1 and 0<=gamma[0]<=1
            grid=np.r_[.74,.8,.85,.9,.93,.95,.97,.98,.99,.995,.998,1.]
            w,est,gain=fit(n,caps*len(grid),amp,gamma,grid)
            costs=list(map(F,w['costs']))
            total=sum(costs)
            # Concave in the inverse tangent. This combination can only
            # increase the allowance. The exact checker verifies the result.
            tangent=total/sum(d/F(t) for d,t in zip(costs,grid))
            print('tangent',float(tangent),flush=True)
            w['costs']=[str(total)]
        else:
            w,est,gain=fit(n,caps,amp,gamma,float(F(tangent)))
        w.update(correction=True,tangent=str(F(tangent)),self_shift=str(shift))
    else:
        w,est,gain=fit(n,caps,amp)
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
    w.update(extra=[],upper=str(u),caps=[r[3] for r in rows],prior_counts=False,powers=[r[2] for r in rows])
    dest.parent.mkdir(exist_ok=True)
    import fcntl
    with (HERE/'work'/'promote.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if dest.exists() and u>=D(ref.read(dest)['upper']): return
        pending=HERE/f'work/pending{n}.json'
        pending.write_text(json.dumps(w,separators=(',',':'))+'\n')
        pending.replace(dest)
    print(n,'saved',u,flush=True)

def candidate(model,c,z,t):
    """Rescale G and a with optimal 2-by-2 block at b11/scale=t."""
    n0=z@model.obj
    alpha=dyad(1/math.sqrt((1-t)**2+4*t*n0))
    u=alpha*dyad(t)
    v=(alpha-1-u)/2
    w=copy.deepcopy(model.w)
    w['b']={'b11':encode(u),'b01':encode(v),'b00':encode(v*v/u+dyad(1e-18))}
    s=alpha*dyad(z[0])
    w['a']=[encode(alpha*dyad(x)) for x in z[1:]]
    for block in w['G']:
        block['entries']=[[encode(s*number(x)) for x in row] for row in block['entries']]
    w['s0_hex']=float(c).hex()
    return w


def power_for(w,correction=False,shift=Q(0)):
    p,obj,f=polynomial(w,return_diagonal=True,shift=shift)
    c=float.fromhex(w['s0_hex'])
    T=.5/(1-c)
    answer=1
    val=lambda x:float(p(dyad(x)))
    for t in np.linspace(1,T,25)[1:]:
        r=math.sqrt(t)
        if correction:
            x,y,z,j=1-t/2,r/2,1-.5/t,.5/r
            P0,P1,P2,P3=[val(a) for a in (x,y,z,j)]
            F1,F2,F3=[float(f(dyad(a))) for a in (y,z,j)]
            for k in range(answer,37):
                q=t**k
                if (q*P0+2*P1-(1-1/q)*F1<0 and
                    P2+2*q*P3-(1-1/q)*(F2+q*F3)<0): break
            answer=k
            continue
        for a,b in [(2*val(r/2),-val(1-t/2)),(val(1-.5/t),-2*val(.5/r))]:
            if a>b>0:
                answer=max(answer,math.ceil(math.log(a/b)/math.log(t)+1e-4))
    return answer


def find_shift(w,c):
    """Choose the largest hundredth keeping the shifted diagonal positive."""
    left=0
    right=101
    _,_,base=polynomial(w,return_diagonal=True)
    _,_,full=polynomial(w,return_diagonal=True,shift=Q(1))
    while right-left>1:
        mid=(left+right)//2
        try:
            positive(base+(full-base)*Q(mid,100),Q(-1),dyad(c))
            left=mid
        except AssertionError:
            right=mid
    return Q(left,100)


def generate(n,files,points,margin,mode,correction=False,shift=Q(0),power=None):
    assert not correction or mode=="weighted"
    assert power is None or (mode=="weighted" and 1<=power<=36)
    candidates={}
    for path in files:
        m=Shrink(json.loads(Path(path).read_text()))
        assert m.n==n
        for c in sorted(set(points)):
            if c>m.c: continue
            for weighted in ([False,True] if mode=='mixed' else [mode=='weighted']):
                for slack in (1e-6,1e-5,1e-4):
                    limit=.5 if weighted and power is None else c
                    z=m.solve(limit,margin=slack,power=power,correction=correction,shift=shift)
                    trial=candidate(m,c,z,1e-14)
                    try:
                        positive(-polynomial(trial)[0],Q(-1),Q(1,2))
                        break
                    except AssertionError:
                        print('pair polynomial needs more slack',n,c,slack,flush=True)
                N=z@m.obj
                key=c,weighted
                if key not in candidates or candidates[key][0]>N:
                    candidates[key]=(N,m,z)
    rows=[]
    with TemporaryDirectory(dir=HERE/'work') as tmp:
        exe=Path(tmp)/'bv3'
        exe.symlink_to(HERE/'bv3')
        for (c,weighted),(N,m,z) in sorted(candidates.items()):
            for frac in (.96,.8,.5,.1,.001):
                t=margin*frac*z[0]/3
                w=candidate(m,c,z,t)
                k=power_for(w,correction,shift) if weighted else 0
                ok=False
                for _ in range(5):
                    try:
                        T,N=cap(w,n,exe,k,correction,shift)
                        rows.append((T,N,k,w))
                        ok=True
                        break
                    except AssertionError as e:
                        print('retry',n,c,frac,k,str(e)[-200:],flush=True)
                        if str(e)=='triangle coefficients':
                            k+=1
                        else:
                            break
                if ok:
                    break
            else:
                raise ValueError(f'no valid certificate {n} {c}')
    rows.sort(key=lambda r:r[:3])
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('files',nargs='+')
    p.add_argument('--points',type=float,nargs='+',required=True)
    p.add_argument('--mode',choices=['mixed','weighted','plain'],default='mixed')
    p.add_argument('--margin',type=float,default=2e-6)
    p.add_argument('--amp',type=float)
    p.add_argument('--tangent')
    p.add_argument('--power',type=int)
    p.add_argument('--self-shift',default='0')
    args=p.parse_args()
    if args.self_shift=='auto':
        assert args.tangent and len(args.files)==1
        shift=find_shift(json.loads(Path(args.files[0]).read_text()),max(args.points))
        print('chosen shift',shift,flush=True)
    else:
        shift=Q(args.self_shift)
    rows=generate(args.n,args.files,args.points,args.margin,args.mode,args.tangent is not None,shift,args.power)
    promote(args.n,rows,args.amp,args.tangent,shift)
