"""Numerical fitting for star.md. Verify any output independently."""
from partner_search import *
from math import comb
class Star(Model):
 def __init__(self,T,p,k,d,tau,nd=2):
    super().__init__(T,p,k,d,taus=[tau],us=())
    self.tau=tau; self.nd=nd
    # cap, W0, q, coefficients of w
    self.nw=3+nd+1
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
    w[:,:,3:]=-j[:,None,None]*self.coef(s)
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
    W[near&allow,3:]=-self.coef(a[near&allow])*self.chi(b[near&allow])[:,None]
    F=allow[:,None]*self.radial(b)
    return W,K,F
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
    return (np.r_[x,w],np.r_[y,v]),other
def work(mod,m,dest,steps=25):
    start=time.time()
    g=mod.makegrid(m,20,280)
    for it in range(steps):
        val=mod.solve(g)
        if val is None:print('FAILED');return
        ores=(pairsep(mod),*more(mod))
        print(it,round(time.time()-start,2),list(map(len,g)),val, [float(f'{q[1].max():.4g}') for q in ores], [float(f'{v:.4g}') for v in mod.b.value],flush=True)
        print('worst',*(q[e.argmax()] for q,e in ores),flush=True)
        eig=[np.linalg.eigvalsh(A.value)[0] for A in mod.M]
        np.savez(dest,z=mod.z.value,b=mod.b.value,G=mod.G.value,aux=mod.aux.value,G0=mod.G0.value,eig=eig,val=val)
        extra=[x[y>t] for (x,y),t in zip(ores,[-2e-7,-1e-6,-1e-8])]
        if not any(map(len,extra)):break
        g=tuple(np.concatenate([g[j],extra[j]]) for j in range(3))
    return val
import sys
import numpy as np
from math import comb,lcm
from fractions import Fraction as Q
import json
from pathlib import Path

def export(src,dest,T,tau,chi,unit=10**16):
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
    z,b=quant(f['z']),quant(f['b'])
    g=[quant(a) for a in gram]
    budget=sum(z)+b[0]+Q(g[0][0][0],131070)
    den=sum((-1)**i*v for i,v in enumerate(z))
    bound=Q(256,40320*den)*budget
    claim='0.%015d'%(1+int(bound*10**15))
    doc=dict(T=str(Q(T)),tau=str(Q(tau)),chi=chi,z=z,b=b,G=g,claim=claim)
    Path(dest).write_text(json.dumps(doc,indent=2)+'\n')
    print('Rounded candidate',claim)

def control(a,b):
    # Bernstein representation of (1-x^a)^b
    c=[sum(Q(comb(b,j)*(-1)**j*comb(i,j*a),comb(a*b,j*a)) for j in range(b+1))
        for i in range(a*b+1)]
    den=lcm(*(x.denominator for x in c))
    return [int(x*den) for x in c]


if __name__=="__main__":
    d,p,k,m=map(int,sys.argv[1:5]); T=Fraction(sys.argv[5])
    tau=Fraction(sys.argv[7])
    mod=Star(float(T),p,k,d,float(tau),int(sys.argv[8]))
    mod.expo,mod.tail=map(int,sys.argv[9:11])
    work(mod,m,sys.argv[6])
    export(sys.argv[6]+'.npz',sys.argv[6]+'.json',T,tau,control(mod.expo,mod.tail))
