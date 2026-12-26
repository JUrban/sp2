"""Numerical fitting of multiple powers with pooled harmonic coefficients."""
from jfit import *
from export import encode
from vf import compact,F,rd,math
import copy

def cheby(p,c):
    h=p.degree()
    x=(1+c)*(.5+.5*np.cos(np.linspace(0,np.pi,h+1)))-1.
    y=np.array([approx(p(dyad(xx))) for xx in x])
    return np.polynomial.Chebyshev.fit(x,y,h,domain=[-1,c])

def make_model(w):
    m=Shrink(w)
    m.T=.5/(1-m.c)
    m.D=cheby(trivar.diagonal(w),m.c)
    return m

def cyclic(m,k):
    g=np.linspace(1,m.T+.0001,18)
    i,j=np.triu_indices(len(g))
    a,b,d=g[i],g[j],1.
    out=None
    for _ in range(3):
        x=(b+d-a)/(2*np.sqrt(b*d))
        v=m.raw(x)
        v[:,0]-=m.D(x)*(1-(b**(-k)+d**(-k))/2)
        out=v*np.asarray(a**k).reshape(-1,1)+(0 if out is None else out)
        a,b,d=b,d,a
    return out/(1+a**k+b**k)[:,None]

def rescale(m,z):
    w=copy.deepcopy(m.w)
    t=dyad(z[0])
    def scale(u):return encode(number(u)*t)
    w['a']=[encode(dyad(a)) for a in z[1:]]
    w['b']={k:scale(x) for k,x in w['b'].items()}
    for block in w['G']:
        block['entries']=[[scale(x) for x in row] for row in block['entries']]
    return w

def optimize(caps,powers,masses=None,h0=1.038,d=121,margin=1.5e-8,dilation=1.,guard=1.,mixed_band=False):
    n=caps[0]['dim']
    models=list(map(make_model,caps))
    assert powers==sorted(powers,reverse=True) and powers[0]<=2*powers[-1]
    assert all(m.T<=r.T for m,r in zip(models,models[1:]))
    old=ref.read(A09/f'certificates/d{n}.json')
    X,Y,cc=kernel(old); cut=.5*(1-float(X[-1]))-1e-5
    stop=1-models[-1].T/2-1e-6
    angular=cheby(angular_poly(n,cc),cut)
    delta=min(.99,1-models[0].T**(-powers[-1])-.00001)
    if masses is None:masses=[round(approx(polynomial(w)[1]),4) for w in caps]
    X,Y,c=[np.array(list(map(approx,q))) for q in (X,Y,cc)]
    B=sum(c)
    linear=float(F(old['between'][0]))
    diagonal=sum(rd.floats(old['long']))/B
    amps=np.arange(1.,1.084,.002)
    j=old['split']
    sign=(-1.)**np.arange(d+1)
    s=float(F(old['s0']))*dilation
    tau=[m.T for m in models]
    edges=s*np.unique(np.r_[1+X,tau])
    sz=[1+len(m.obj) for m in models]
    ext=len(amps)+sum(sz)
    N=d+1+ext
    no=d+1+len(amps)
    blocks=[slice(no+sum(sz[:i]),no+sum(sz[:i+1])) for i in range(len(sz))]
    def rows(x):
        u=abs(x)
        A=compact.lag(n,d,u)
        Fourier=x<s-.01
        A[Fourier]*=-sign
        H=np.zeros((len(x),N))
        H[:,:d+1]=A
        ind=(~Fourier)&(u<2.1*s)
        w=u[ind]/s-1
        h=amps[None,:]*np.exp(-np.interp(w,X,Y))[:,None]
        factor=np.where(w[:,None]>X[j]+1e-10,2*linear-diagonal*h,np.where(w[:,None]<X[j]-1e-10,2-h,np.minimum(2-h,2*linear-diagonal*h)))
        H[ind,d+1:no]=np.where(w[:,None]<X[-1]-1e-10,-h*factor/B,0)
        for block,m,k,M in zip(blocks,models,powers,masses):
            q=np.where(1+w<m.T-1e-10,(1+w)**(-k),0.)
            H[ind,block.start]=-(2*M-q)*q/M**2
            H[ind,block.start+1]=m.obj[0]*q/M**2
            H[ind,block.start+2:block.stop]=(q[:,None]/M)**2
        H[ind,d+1:]*=np.exp(u[ind]/2)[:,None]
        return H/np.max(abs(H),axis=1,keepdims=True)
    obj=np.zeros(N);obj[:no]=1.
    terms=[];fields=[]
    for block,m,k in zip(blocks,models,powers):
        obj[block.start]=1
        a=cyclic(m,k)
        c0=np.zeros((len(a),N));c0[:,block.start]=1;c0[:,block.start+1:block.stop]=a
        terms.append(guard*c0)
        def local(x,m=m,block=block):
            v=np.zeros((len(x),N))
            v[:,block.start]=1;v[:,block.start+1:block.stop]=m.raw(x)
            return v*guard
        fields.append((stop,.5,local))
    for j0 in range(len(models)):
        def field(x,j0=j0):
            out=np.zeros((len(x),N))
            for i in range(j0,len(models)):
                m=models[i]
                z=m.raw(x)
                if j0:z[:,0]-=.5*delta*m.D(x)
                b=blocks[i]
                out[:,b.start]=1
                out[:,b.start+1:b.stop]=z
                out[:,b]*=(B/masses[i])**2
            return out*guard
        def charged(x,field=field):
            M=field(x)
            M[:,d+1:no]=guard*angular(x)[:,None]*(2*h0*amps-h0*h0)
            return M
        if mixed_band:
            a,b=(.115,.139) if n==10 else (.144,.164)
            def band(x,field=field):
                M=field(x)
                M[:,d+1:no]=-guard*.0004*(2*h0*amps-h0*h0)
                return M
            fields.extend([(-1.,cut,charged),(cut,a,field),(a,b,band),(b,stop,field)])
        else:
            fields.extend([(-1.,cut,charged),(cut,stop,field)])
    scans=[]
    for l,u,func in fields:
        terms.append(func(np.linspace(l,u,61)))
        grid=np.linspace(l,u,2801)
        scans.append((grid,func(grid),func))
    static=np.vstack(terms)
    all_knots=X
    limit=4*d+2*n+40
    def grid(k):
        end=np.geomspace(limit,6400 if d<=141 else 1450,65)
        return np.r_[edges,np.linspace(s,s+4,20*k,endpoint=False),
                     np.linspace(np.sqrt(s+4),np.sqrt(limit),d*k,endpoint=False)**2,end,
                     -np.linspace(0,np.sqrt(limit),d*k,endpoint=False)**2,-end]
    solve=compact.lp(obj,np.r_[sign,np.zeros(ext)],margin,ext)
    grid0=np.unique(np.r_[grid(18),np.linspace(s,s*(1+all_knots[-1]),8501)])
    M=rows(grid0)
    z=solve(np.vstack([rows(grid(4)),-np.eye(N)[d],static]))
    for it in range(32):
        f=M@z
        take=np.flatnonzero((f[1:-1]>f[:-2])&(f[1:-1]>=f[2:]))+1
        take=take[grid0[take-1]*grid0[take+1]>0]
        x=grid0[take].copy()
        step=(grid0[take+1]-grid0[take-1])/2
        for jj in range(4):
            D=rows(np.r_[x-step,x,x+step]).reshape(3,len(x),-1)
            p,m,q=(D@z)/np.linalg.norm(D,axis=2)
            x+=step*np.where(p+q<2*m,np.clip(.5*(p-q)/np.minimum(p+q-2*m,-1e-50),-1.,1.),0.)
            step*=.1
        C=rows(np.r_[x,grid0[take],edges,grid0[[0,-1]]])
        constraints=[C,static]
        for points,a,func in scans:
            v=a@z
            idx=np.where((v[1:-1]>=v[:-2])&(v[1:-1]>=v[2:]))[0]+1
            if len(idx):
                x=points[idx]+.5*(points[1]-points[0])*(v[idx-1]-v[idx+1])/np.minimum(-1e-30,v[idx-1]+v[idx+1]-2*v[idx])
                constraints.append(func(x))
        C=np.vstack(constraints)
        val=C@z
        if val.max()<-margin*.25:break
        z=solve(C[val>=-margin*.55])
    else: raise ValueError('radial exchange failed')
    weights=z[d+1:no];amp=amps@weights/weights.sum()
    est=(z@obj)*(s/8)**(n/2)/math.gamma(1+n/2)/(sign@z[:d+1])
    print('LP',n,it,est,amp,flush=True)
    pool=[];costs=[]
    for block,m,k,mass in zip(blocks,models,powers,masses):
        d0=z[block.start]
        r=rescale(m,z[block.start+1:block.stop]/d0)
        print('part',m.c,k,'N',approx(polynomial(r)[1]),'tangent',mass,'cost',d0,'scale',z[block.start+1]/d0,flush=True)
        pool.append(dict(cap=r,power=k,mass=str(F(mass)),split_triangle=r['d_bv']>=18))
        costs.append(str(F(d0)))
    t1=1/(2*(1-dyad(models[0].c)))
    delta_exact=1-t1**(-powers[-1])
    return dict(old,s0=str(F(s)),margin=margin,amplitude=str(F(amp)),C=str(F(weights.sum())),
                laguerre=[str(F(p)) for p in z[:d+1]],costs=costs,cut=str(dyad(cut)),
                stop=str(dyad(stop)),delta=str(delta_exact),pooled=pool,mixed_band=mixed_band,extra=[],prior_counts=False)

def promote(f):
    n=f['n']
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        if (HERE/"bv3").exists(): exe.symlink_to(HERE/"bv3")
        else: compile_checker(exe)
        den,pairs,model=verify_pool(f,n,exe)
    u=D(str(float(den.mid())))
    u=u.quantize(D(1).scaleb(u.adjusted()-13),rounding=ROUND_CEILING)
    if not den<arb(ref.rational(str(u))):
        u+=D(1).scaleb(u.adjusted()-13)
    assert 0<den<arb(ref.rational(str(u)))
    f.update(upper=str(u))
    dest=HERE/f'joint/d{n}.json'
    if not dest.exists() or u<D(ref.read(dest)['upper']):
        dest.write_text(json.dumps(f,separators=(',',':'))+'\n')
        print(n,'saved',u,flush=True)
    return u

if __name__=="__main__":
    data=[];band=False
    for path in sys.argv[1:]:
        w=ref.read(Path(path))
        band=band or w.get('mixed_band',False)
        data.extend(w.get('pooled',w.get('weighted',[w])))
    f=optimize([w["cap"] for w in data],[w["power"] for w in data],mixed_band=band)
    print("verified upper",promote(f))
