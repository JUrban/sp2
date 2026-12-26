"""Experimental search for partner.md. Its output needs exact checks."""
import numpy as np
from even_probe import lag
import cvxpy as cp
import sys,time,json
from fractions import Fraction
from pathlib import Path
N=65535
def angle(t,p):
    z=[np.ones_like(t),t]
    for j in range(1,2*p):
        z.append(((2*j+14)*t*z[-1]-j*z[-2])/(j+14))
    return np.array(z[::2]).T
def cheb(m):
    return .5*(1-np.cos(np.linspace(0,np.pi,m)))
class Model:
 def __init__(self,T=.1,p=3,k=2,d=25,taus=None,us=(12,),sl=4):
    self.T=T;self.p=p;self.k=k;self.d=d;self.s=16.; self.B=B=True; self.sl=sl
    if taus is None:
        taus=[min(T,.2)]
    self.taus=np.array(taus)
    self.wt=np.array([(t,u) for t in taus for u in us]).reshape(-1,2)
    self.r=2+1/sl if B else 2+T
    self.nw=len(self.wt)+int(B)
    self.scale=[.001,.18,2.,4.,5.,4.,4.,4.,4.,4.]
    self.center=110.
    self.z=cp.Variable(d+1)
    self.b=cp.Variable(self.nw)
    self.M=[cp.Variable((k+int(i==0),)*2,symmetric=True) for i in range(p+1)]
    self.G=cp.hstack([cp.reshape(m[-k:,-k:],(k*k,),order='C')*self.scale[j] for j,m in enumerate(self.M)])
    self.aux=self.M[0][0,1:]*np.sqrt(self.scale[0])*self.center
    self.G0=self.M[0][0,0]*(self.center**2)
    self.cost=np.r_[[16.] if B else [],(self.wt[:,1]+1)*.5]
    self.sig=(-1.)**np.arange(d+1)
    self.limit=4*d+115
 def radial(self,s):
    return 2*N*np.exp(-self.s*s[:,None]/2)*lag(16,self.d,self.s*s)
 def weights(self,s):
    W=np.where(s[:,None]<2-self.wt[:,0]-1e-10,(self.wt[:,1]+1)*.5,np.where(s[:,None]<=2+self.wt[:,0]+1e-10,1.,0.))
    if self.B:
        t=self.sl*(s-2)
        W0=np.where(t>=0,np.maximum(0,1-t),np.where(t<-1-1.e-10,16.,1-12*t))
        W=np.c_[W0,W]
    return W
 def pol(self,s):return np.polynomial.chebyshev.chebvander(2*(s-1)/self.T-1,self.k-1)
 def geom(self,s):
    mask=(s<=1+self.T+1e-11)
    A=self.pol(np.minimum(1+self.T,s))*mask[:,None]
    return A,np.tile((A[:,:,None]*A[:,None,:]).reshape(len(s),self.k**2)*.5,(1,self.p+1))
 def rays(self,x):
    A=lag(16,self.d,abs(x))
    A[x<=0]*=-self.sig
    return A/np.max(abs(A),axis=1)[:,None]
 def makegrid(self,m,pm,mm):
    S=cheb(m)*self.T+1.
    a,b=S[np.triu_indices(m)[0]],S[np.triu_indices(m)[1]]
    # angle param via b=|x+y|^2
    lo=a+b; hi=2*lo-1
    V=np.c_[lo[:,None]+(hi-lo)[:,None]*cheb(pm),2*lo-2]
    pts=np.r_[2+self.taus,2+self.taus+3e-9,2.25]
    V=np.concatenate([V,np.broadcast_to(pts,(len(a),len(pts)))],axis=1)
    w=(V>=lo[:,None]-1e-11)&(V<=hi[:,None]+1.e-11)
    i,j=np.where(w)
    pairs=np.column_stack([a[i],b[i],V[i,j]])
    M=mm
    cut=np.r_[1.,1+self.T,2-self.taus,2.,2+self.taus,self.r]
    if self.B:cut=np.r_[cut,2-1/self.sl]
    Y=np.unique(np.r_[np.linspace(1,self.r,M),cut,cut+3e-9,cut-3e-9])
    Y=Y[(Y>=1)&(Y<=self.r)]
    D=self.d*4
    X=np.r_[np.linspace(np.sqrt(self.r*self.s),np.sqrt(self.limit),D)**2,np.geomspace(self.limit,3500,40),
                   -np.linspace(0,np.sqrt(self.limit),D)**2,-np.geomspace(self.limit,3500,40)]
    return pairs,Y,X
 def pairdata(self,pairs):
    r,s,b=pairs.T
    t=(b-r-s)/(2*np.sqrt(r*s));a=2*(r+s)-b
    m1=self.pol(r)
    m2=self.pol(s)
    K=(angle(t,self.p)[:,:,None,None]*m1[:,None,:,None]*m2[:,None,None,:]).reshape(len(r),-1)
    W=np.where(b[:,None]<=2+self.wt[:,0]+1e-10,1./self.wt[:,1],0.)
    if self.B:W=np.c_[np.zeros(len(b)),W]
    allow=(a<2-1.e-10)
    W-=allow[:,None]*self.weights(b)
    F=allow[:,None]*self.radial(b)
    return W,K,F
 def objective(self):
    return cp.sum(self.z)+self.b@self.cost+self.G0/(2*N)
 def solve(self,g,sz=1,verbose=False):
    pairs,Y,X=g
    cons=[self.sig@self.z==1.,self.b>=0]+[v>>1.e-8*np.eye(v.shape[0]) for v in self.M]
    W,K,F=self.pairdata(pairs)
    A,D=self.geom(Y)
    R=self.radial(Y)
    sc=np.maximum(1,np.max(abs(R),axis=1))**-.5
    cons.extend([
        self.rays(X)@self.z<=-3e-8,
        cp.multiply(sc,R@self.z+A@self.aux+D@self.G-self.weights(Y)@self.b)<=-3e-6,
        (W@self.b+K@self.G+F@self.z)*100<=-4.e-5])
    prob=cp.Problem(cp.Minimize(self.objective()),cons)
    result=prob.solve(solver='CLARABEL',tol_gap_abs=1.e-8,tol_gap_rel=1.e-8,tol_feas=1.e-9,max_iter=150,verbose=verbose)
    if self.z.value is None:return
    self.a=[np.array(c.dual_value) for c in cons[-3:]]
    return result*(self.s/8)**8/40320


def regions(m):
    T=m.T
    cuts=sorted(set([0.,T,2*T,4*T,1.,1+2*T,1+4*T,1/m.sl]+[float(v) for v in m.taus]))
    for l,r in zip(cuts,cuts[1:]):
        if r-l<1e-10:continue
        for sign in [0,1]:
            for side in [0,1]:
                def lim(u):
                    a,b=(max(0.,(u-1)*.5),min(2*T,u/2)) if sign else (u/2,min(2*T,u))
                    return max(a,side*T),min(b,(1+side)*T)
                c,d=lim((l+r)*.5)
                if d-c>1.e-10:yield (l,r,*lim(l),*lim(r),sign)
def pairsep(m):
    regs=np.array(list(regions(m)))
    def coords(y):
        I=y[:,0].astype(int)
        x,v,z=y[:,1:].T
        l,r,a,b,c,d,sign=regs[I].T
        U=l+(r-l)*x
        L=(a+(b-a)*v)*(1-x)+(c+(d-c)*v)*x
        h=np.minimum(L,2*m.T-L)*z
        s,q=1+.5*(L-h),1+.5*(L+h)
        return np.c_[s,q,2+U]
    grid=np.array(np.meshgrid(np.arange(len(regs)),cheb(23),cheb(9),cheb(6),indexing='ij')).reshape((4,-1)).T
    # Evaluate interior points approaching both sides of every face.
    def evalp(grid):
        pts=coords(grid)
        W,K,F=m.pairdata(pts)
        return W@m.b.value+K@m.G.value+F@m.z.value
    # Shrink slightly on both sides to capture jumps.
    grid[:,1:]=1.e-7+(1-2.e-7)*grid[:,1:]
    init=evalp(grid)
    box=init.reshape(len(regs),23,9,6)
    mask=box>-0.006
    for ax in range(1,4):
        left=box.take(np.maximum(np.arange(box.shape[ax])-1,0),axis=ax)
        right=box.take(np.minimum(np.arange(box.shape[ax])+1,box.shape[ax]-1),axis=ax)
        mask&=(box>=left)&(box>=right)
    y=grid[mask.ravel()].copy()
    if not len(y):y=grid[[np.argmax(init)]]
    vmax=evalp(y)
    for it in range(26):
        step=.06*.59**it
        for j in (1,2,3):
            off=np.zeros_like(y)
            off[:,j]=step
            q=np.r_[y-off,y+off]
            q[:,1:]=np.clip(q[:,1:],0,1)
            lo,hi=evalp(q).reshape(2,-1)
            yy=y.copy()
            yy[:,j]+=step*np.clip(.5*(lo-hi)/np.minimum(lo+hi-2*vmax,-1.e-60),-1.,1.)
            yy[:,j]=np.clip(yy[:,j],0,1)
            mid=evalp(yy)
            best=np.argmax(np.array([vmax,lo,hi,mid]),axis=0)
            for i,(piece,v) in enumerate([(q[:len(y)],lo),(q[len(y):],hi),(yy,mid)]):
                ok=best==i+1
                y[ok]=piece[ok];vmax[ok]=v[ok]
    # Bounded multivariate Newton steps to catch slanted ridges.
    for it in range(10):
        h=.0004*.73**it
        basis=np.eye(4)[1:]*h
        moves=np.r_[basis,-basis,np.array([basis[i]+basis[j] for i,j in ((0,1),(0,2),(1,2))])]
        fixed=(y[:,1:]<=1e-8)|(y[:,1:]>=1-1e-8)
        # Reverse finite difference near the upper face to keep all mixed terms inside.
        sign=np.where(y<.5,1.,-1.)
        grid=y[None,:,:]+moves[:,None,:]*sign
        test=evalp(grid.reshape(-1,4)).reshape(9,len(y))
        grad=((test[:3]-test[3:6])*.5).T
        diag=(test[:3]+test[3:6]-2*vmax).T
        H=np.zeros((len(y),3,3))
        for i in range(3):H[:,i,i]=diag[:,i]
        for j,(a,b) in enumerate(((0,1),(0,2),(1,2))):
            H[:,a,b]=H[:,b,a]=test[j+6]-test[a]-test[b]+vmax
        H*=~(fixed[:,:,None]|fixed[:,None,:])
        grad*=~fixed
        H-=fixed[:,:,None]*np.eye(3)[None,:,:]*h*h
        ev,U=np.linalg.eigh(H)
        step=(U@((U.swapaxes(1,2)@grad[:,:,None])/np.maximum(-ev[:,:,None],h*h*1.e-6)))[:,:,0]
        trial=np.repeat(y[None,:,:],4,axis=0)
        dif=h*sign[:,1:]*step
        dif/=np.maximum(1.,np.max(abs(dif),axis=1)[:,None]/.12)
        trial[:,:,1:]=np.clip(y[:,1:]+dif[None,:,:]*np.array([1.,.5,.25,.125])[:,None,None],0.,1.)
        test=evalp(trial.reshape(-1,4)).reshape(4,len(y))
        sel=test.argmax(axis=0)
        idx=np.arange(len(y))
        best=test[sel,idx]
        good=best>vmax
        y[good]=trial[sel,idx][good]
        vmax[good]=best[good]
    pts=coords(y)
    return pts,evalp(y)
def peaks(x,fun):
    e=fun(x)
    pk=np.flatnonzero((e[1:-1]>=e[:-2])&(e[1:-1]>=e[2:]))+1
    if not len(pk):return x[[e.argmax()]],e[[e.argmax()]]
    y=x[pk]
    step=abs(x[pk+1]-x[pk])
    for _ in range(6):
        lo,mid,hi=fun(np.r_[y-step,y,y+step]).reshape(3,-1)
        y+=step*np.clip(.5*(lo-hi)/np.minimum(lo+hi-2*mid,-1.e-60),-1.,1.)
        step*=.15
    vals=np.r_[x[[e.argmax()]],y]
    return vals,fun(vals)
def sep(m):
    def radial(Y):
        A,D=m.geom(Y)
        return m.radial(Y)@m.z.value+A@m.aux.value+D@m.G.value-m.weights(Y)@m.b.value
    w,v=peaks(np.linspace(1.,m.r,6001),radial)
    ok=(w>=1.)&(w<=m.r)
    w,v=w[ok],v[ok]
    def real(Y):return m.rays(Y**2)@m.z.value
    def dual(Y):return m.rays(-Y**2)@m.z.value
    r,e=peaks(np.linspace(np.sqrt(m.r*m.s),np.sqrt(m.limit),m.d*60),real)
    q,f=peaks(np.linspace(0,np.sqrt(m.limit),m.d*60),dual)
    t=np.r_[r**2,-q**2];err=np.r_[e,f]
    ok=(t<=0)|(t>=m.r*m.s)
    return (w,v),(t[ok],err[ok])
def run(mod,m,dest,steps=25):
    start=time.time()
    g=mod.makegrid(m,20,280)
    for it in range(steps):
        val=mod.solve(g)
        if val is None:print('FAILED');return
        ores=(pairsep(mod),*sep(mod))
        print(it,round(time.time()-start,2),list(map(len,g)),val, [float(f'{q[1].max():.4g}') for q in ores], [float(f'{v:.4g}') for v in mod.b.value],flush=True)
        print('worst',*(q[e.argmax()] for q,e in ores),flush=True)
        eig=[np.linalg.eigvalsh(A.value)[0] for A in mod.M]
        np.savez(dest,z=mod.z.value,b=mod.b.value,G=mod.G.value,aux=mod.aux.value,G0=mod.G0.value,eig=eig,val=val)
        extra=[x[y>t] for (x,y),t in zip(ores,[-2e-7,-1e-6,-1e-8])]
        if not any(map(len,extra)):break
        g=tuple(np.concatenate([g[j],extra[j]]) for j in range(3))
    return val

def export(src,dest,T,terms,unit=10**16):
    f=np.load(src)
    aux=f['aux']
    k=len(aux)
    G=f['G'].reshape(-1,k,k)
    def quant(x):
        if np.ndim(x):return [quant(v) for v in x]
        return round(float(x)*unit)
    gram=[np.block([[f['G0'],aux[None,:]],[aux[:,None],G[0]]]),*G[1:]]
    for matrix in gram:
        adj=max(0.,2.e-11-np.linalg.eigvalsh(matrix)[0])
        if adj:matrix+=np.eye(len(matrix))*adj
    z,b=quant(f['z']),quant(np.maximum(0,f['b']))
    g=[quant(a) for a in gram]
    budget=sum(z)+16*b[0]+sum(Fraction((u+1)*v,2) for (_,u),v in zip(terms,b[1:]))+Fraction(g[0][0][0],2*N)
    den=sum((-1)**i*v for i,v in enumerate(z))
    bound=Fraction(256,40320*den)*budget
    claim='0.%015d'%(1+int(bound*10**15))
    doc=dict(T=str(Fraction(T)),terms=[[str(Fraction(t)),u] for t,u in terms],z=z,b=b,G=g,claim=claim)
    Path(dest).write_text(json.dumps(doc,indent=2)+'\n')
    print('Rounded candidate',claim)

if __name__=="__main__":
    d,p,k,m=map(int,sys.argv[1:5]); T=Fraction(sys.argv[5])
    u=tuple(map(int,sys.argv[8:]))
    t=[Fraction(v) for v in sys.argv[7].split(',')]
    mod=Model(float(T),p,k,d,taus=list(map(float,t)),us=u)
    run(mod,m,sys.argv[6])
    export(sys.argv[6]+'.npz',sys.argv[6]+'.json',T,[(a,v) for a in t for v in u])
