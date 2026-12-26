"""Numerical fitting for quad.md. Requires full-domain verification."""
from partner_search import *
from math import comb
class Star(Model):
 def __init__(self,T,p,k,d,tau,nd=2):
    super().__init__(T,p,k,d,taus=[tau],us=())
    self.tau=tau; self.nd=nd
    # cap, W0, q, coefficients of w
    self.nw=3+nd+1+4
    self.b=cp.Variable(self.nw)
    self.cost=np.r_[1.,np.zeros(self.nw-1)]
    self.r=2+tau
    self.sl=1/tau
    l=(tau/(2+tau))**2
    self.K=int(np.floor((16-16*l)/(1-16*l)+1e-8))
    assert 0<tau<.65 and tau<=T
 def coef(self,s):
    t=(s-2)/self.tau+1
    return np.array([comb(self.nd,j)*t**j*(1-t)**(self.nd-j) for j in range(self.nd+1)]).T
 def chi(self,s):
    return np.maximum(0.,1-np.maximum(0.,(s-2)/self.tau)**self.expo)**self.tail
 def weights(self,s):
    v=np.zeros((len(s),self.nw))
    v[s<2.-1e-10,0]=1.
    v[s>=2.-1e-10,1]=self.chi(s[s>=2.-1e-10])
    return v
 def bycount(self,s):
    # All multiplicities, except 0, of partners of a line below 2
    j=np.arange(1,self.K+1)
    w=np.zeros((len(j),len(s),self.nw))
    w[:,:,0]=1.
    w[:,:,2]=(j*(j-1)/2.)[:,None]
    w[:,:,3:-4]=-j[:,None,None]*self.coef(s)
    return w
 def pairdata(self,pairs):
    r,s,b=pairs.T
    t=(b-r-s)/(2*np.sqrt(r*s));a=2*(r+s)-b
    m1=self.pol(r)
    m2=self.pol(s)
    K=(angle(t,self.p)[:,:,None,None]*m1[:,None,:,None]*m2[:,None,None,:]).reshape(len(r),-1)
    W=np.zeros((len(b),self.nw))
    allow=(a<2-1.e-10)
    near=b<self.r+1.e-10
    W[:,2]=(~allow)*self.chi(a)*self.chi(b)
    W[near&allow,3:-4]=-self.coef(a[near&allow])*self.chi(b[near&allow])[:,None]
    L=r+s-2
    pos=(L<=self.e+1e-10)&(a>=self.l-1e-10)&(a<=self.u+1e-10)
    W[pos,-3:]=-self.positive(a[pos])
    neg=(L<=2*self.e+1e-10)&(a>=1.22-1.e-10)&(a<=3-self.l+2*self.e+1.e-10)
    cap=np.select([a<q-1.e-10 for q in (1.4,1.45,1.47,1.48)],[150,90,55,48],default=45)
    W[neg,-4]=(cap[neg]-1)*.5
    F=allow[:,None]*self.radial(b)
    return W,K,F
 def positive(self,a):
    x=(a-self.l)/(self.u-self.l)
    return np.c_[(1-x)**2,2*x*(1-x),x*x]
 def local(self,Y):
    v=np.arange(1,41)
    w=np.zeros((len(v),len(Y),self.nw))
    w[:,:,0]=1.
    w[:,:,-4]=(v*(v-1)/2.)[:,None]
    w[:,:,-3:]=-v[:,None,None]*self.positive(Y)
    return w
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
    j=np.arange(1,self.K+1)
    s=Y[(Y>=2-self.tau-1e-12)&(Y<=2+1e-12)]
    arr=self.bycount(s).reshape(-1,self.nw)
    cons.extend([j*self.b[1]-(j*(j-1)*.5)*self.b[2]<=self.b[0]-3e-7,
        np.tile(self.radial(s), (len(j),1))@self.z-arr@self.b<=-3e-6])
    y=Y[(Y>=self.l-1.e-12)&(Y<=self.u+1.e-12)]
    arr=self.local(y)
    cons.append(np.tile(self.radial(y),(len(arr),1))@self.z-arr.reshape(-1,self.nw)@self.b<=-3e-6)
    prob=cp.Problem(cp.Minimize(self.objective()),cons)
    result=prob.solve(solver='CLARABEL',tol_gap_abs=1.e-8,tol_gap_rel=1.e-8,tol_feas=1.e-9,max_iter=150,verbose=verbose)
    if self.z.value is None:return
    return result*(self.s/8)**8/40320

def more(m):
    def radial(Y):
        return m.radial(Y)@m.z.value-np.min(m.bycount(Y)@m.b.value,axis=0)
    w,v=peaks(np.linspace(2.-m.tau,2.,1201),radial)
    ok=(w>=2.-m.tau)&(w<=2.)
    w,v=w[ok],v[ok]
    (x,y),other=sep(m)
    def pos(Y):
        return m.radial(Y)@m.z.value-np.min(m.local(Y)@m.b.value,axis=0)
    r,e=peaks(np.linspace(m.l,m.u,1001),pos)
    ok=(r>=m.l)&(r<=m.u)
    return (np.r_[x,w,r[ok]],np.r_[y,v,e[ok]]),other
def corners(m,full=False):
    L=np.r_[0.,m.e,m.e+3.e-9,2*m.e]
    A=np.r_[1.22,1.4-3.e-9,1.45-3.e-9,1.47-3.e-9,1.48-3.e-9,3.-m.l+2*m.e,m.l-3e-9,m.l,(m.l+m.u)*.5,m.u,m.u+3.e-9]
    if full:
        L=np.r_[L,cheb(5)*m.e,cheb(5)*m.e+m.e+3.e-9]
        A=np.r_[A,np.linspace(m.l,m.u,81),np.linspace(1.38,1.55,91)]
    a,s,v=np.meshgrid(A,L,[0.,.5],indexing='ij')
    a,s,v=[z.ravel() for z in (a,s,v)]
    return np.c_[1.+s*v,1.+s*(1.-v),4+2*s-a]
def allpairs(m):
    p,q=pairsep(m)
    pts=corners(m,True)
    W,K,F=m.pairdata(pts)
    err=W@m.b.value+K@m.G.value+F@m.z.value
    bad=np.argsort(-err)[:20]
    return np.concatenate([p,pts[bad]]),np.r_[q,err[bad]]
def work(mod,m,dest,steps=25):
    start=time.time()
    g=mod.makegrid(m,20,280)
    g=(np.r_[g[0],corners(mod)],np.r_[g[1],mod.l,mod.u,(mod.l+mod.u)/2],g[2])
    for it in range(steps):
        val=mod.solve(g)
        if val is None:print('FAILED');return
        ores=(allpairs(mod),*more(mod))
        print(it,round(time.time()-start,2),list(map(len,g)),val, [float(f'{q[1].max():.4g}') for q in ores], [float(f'{v:.4g}') for v in mod.b.value],flush=True)
        print('worst',*(q[e.argmax()] for q,e in ores),flush=True)
        eig=[np.linalg.eigvalsh(A.value)[0] for A in mod.M]
        np.savez(dest,z=mod.z.value,b=mod.b.value,G=mod.G.value,aux=mod.aux.value,G0=mod.G0.value,eig=eig,val=val)
        extra=[x[y>t] for (x,y),t in zip(ores,[-2e-7,-1e-6,-1e-8])]
        if not any(map(len,extra)):break
        g=tuple(np.concatenate([g[j],extra[j]]) for j in range(3))
    return val
from star_search import export,Q
if __name__=="__main__":

    import sys
    d,p,k,m,T,dst,tau,nd,lo,hi,e=sys.argv[1:12]
    mod=Star(float(T),int(p),int(k),int(d),float(tau),int(nd))
    mod.expo,mod.tail=1,1
    mod.l,mod.u,mod.e=map(float,(lo,hi,e))
    work(mod,int(m),dst)
    export(dst+'.npz',dst+'.json',T,tau,[1,0])
    f=Path(dst+'.json')
    obj=json.loads(f.read_text())
    obj['b'],obj['rel']=obj['b'][:-4],obj['b'][-4:]
    obj['zone']=[str(Q(v)) for v in (lo,hi,e)]
    f.write_text(json.dumps(obj,indent=2)+'\n')
