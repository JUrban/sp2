"""Joint angular and diagonal-corrected BV3 discovery, based on a19.
Only jcheck.py certifies the final witnesses.
"""
import argparse,ctypes as ct, math, sys, time, subprocess
from pathlib import Path
import numpy as np
from numpy.polynomial.chebyshev import chebvander,chebmulx
from scipy.ndimage import maximum_filter
from scipy.special import eval_gegenbauer
from scipy.optimize import minimize
A19=Path(__file__).resolve().parents[2]/'a19'/'bv3'
sys.path.insert(0,str(A19))
import fast,re,os
from export import export,check_pair
from certificate import triple_input

HERE=Path(__file__).resolve().parent
def mesh(c,m):
    x=np.linspace(-1,c,m)
    i,j=np.triu_indices(len(x))
    u,v=x[i],x[j]
    h=np.sqrt((1-u*u)*(1-v*v))
    lo=np.maximum(v,u*v-h)
    hi=np.minimum(c,u*v+h)
    ok=lo<=hi+1e-14
    w=lo[ok,None]+(hi-lo)[ok,None]*np.linspace(0,1,(m+1)//2)
    return np.unique(np.stack(np.broadcast_arrays(u[ok,None],v[ok,None],w),axis=2).reshape(-1,3),axis=0)

class BV:
    def __init__(self,n,d,c,kmax,reg,tm,pm,weighted=False,trim=0):
        self.weighted,self.trim=weighted,trim
        self.n,self.d,self.c,self.kmax,self.reg=n,d,c,min(kmax,d),reg
        self.tm,self.pm=tm,pm
        self.blocks=[]
        start=2*d
        q=np.ones(start)
        x=np.linspace(-.999,c,400)
        for k in range(self.kmax+1):
            m=d+1-k
            j,i=np.tril_indices(m)
            C=np.eye(m)
            if k==0:
                C[:,0]=0
                C[-1,0]=30/chebvander((3-c)/(1+c),d)[0,-1]
                for r in range(1,m):
                    a=np.eye(m)[r-1]
                    C[:,r]=(3-c)/2*a; C[:r+1,r]-=(1+c)/2*chebmulx(a)
            T=chebvander((2*x+1-c)/(1+c),m-1)@C
            if k==0:
                T[:,0]=0
            W=((1-x**2)**(k+1))[:,None]*T
            L=np.linalg.cholesky(T.T@W/len(x)+.0001*np.eye(m))
            if k==0: L[0,0]=1
            C=C@np.linalg.inv(L.T)
            # Scale the short modes separately.
            if k==0: C[:,1:]*=.2
            sl=slice(start,start+len(i))
            start+=len(i)
            off=np.where(i==j,1,np.sqrt(.5))
            self.blocks.append((sl,C,i,j,off))
            q=np.r_[q,np.where(i==j,reg,0.)]
        q[2*d]=900
        self.q=q
        tag=HERE/f'scan_{n}_{d}_{self.kmax}_{os.getpid()}.so'
        subprocess.run(['c++','-O3','-march=native','-fPIC','-shared',f'-DN={n}',f'-DD={d}',f'-DKMAX={self.kmax}',str(A19/'scan.cpp'),'-o',str(tag)],check=True)
        self.lib=ct.CDLL(str(tag))
        tag.unlink()
        self.lib.evaluate.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p]
        self.lib.evaluate.restype=ct.c_double
        self.lib.grid.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p]
        self.lib.grid.restype=None
        self.nx=43
        a=np.linspace(np.arccos(c),2*np.pi/3,self.nx)[:,None,None]
        r=np.linspace(0,1,self.nx)
        b=a+(np.pi-1.5*a)*r[None,:,None]
        h=b+np.minimum(a,2*np.pi-a-2*b)*r
        self.grid=np.cos(np.stack(np.broadcast_arrays(h,b,a),axis=3)).reshape(-1,3)
        self.pgrid=np.linspace(-1,.5,3001)
        self.eval_pair=self.pair(self.pgrid)
        from fit import kernel,A09,ref
        x,y,c=kernel(ref.read(A09/f'certificates/d{n}.json'))
        self.cut=.5*(1-float(x[-1]))-1e-5
        self.order=np.arange(len(c))
        fac=(n-2)/2
        self.ac=np.array(list(map(float,c)))/eval_gegenbauer(self.order,fac,1)
        self.scale=float(os.environ['ALLOW'])
    def allowed(self,x):
        return np.where(x<self.cut,-self.scale*(eval_gegenbauer(self.order,(self.n-2)/2,x[:,None])@self.ac),0.)

    def vals(self,tx):
        r=np.zeros((len(tx),len(self.q)))
        u,v,t=tx.T
        c=self.c
        for _ in range(3):
            u,v,t=v,t,u
            U=chebvander((2*u+1-c)/(1+c),self.d)
            V=chebvander((2*v+1-c)/(1+c),self.d)
            h=np.ones_like(u)
            old=h*0
            for k,(sl,C,i,j,off) in enumerate(self.blocks):
                A=U[:,:len(C)]@C
                B=V[:,:len(C)]@C
                r[:,sl]+=(A[:,i]*B[:,j]+A[:,j]*B[:,i])*off*h[:,None]*np.where(i==j,.5,1)
                z=(2*k+self.n-3)/(k+self.n-3)
                h,old=z*(t-u*v)*h+(1-z)*(1-u*u)*(1-v*v)*old,h
        return r

    def pair(self,x):
        r=self.vals(np.c_[x,x,x*0+1])
        a=np.arange(1,2*self.d+1)
        r[:,:2*self.d]=eval_gegenbauer(a,(self.n-2)/2,x[:,None])/eval_gegenbauer(a,(self.n-2)/2,1)
        return r

    def check(self,w):
        if self.weighted:
            from weighted import weighted_pair
            return weighted_pair(w,80)
        return check_pair(w)

    def diag(self,x):
        r=np.zeros((len(x),len(self.q)))
        U=chebvander((2*x+1-self.c)/(1+self.c),self.d)
        for k,(sl,C,i,j,off) in enumerate(self.blocks):
            A=U[:,:len(C)]@C
            r[:,sl]=2*A[:,i]*A[:,j]*off*((1-x*x)**k)[:,None]*np.where(i==j,.5,1)
        return r

    def cyc(self):
        if hasattr(self,"cache"):return self.cache
        T=.5/(1-self.c)
        grid=np.linspace(1,T+.0001,12)
        i,j=np.triu_indices(len(grid))
        A,B=grid[i],grid[j]
        k=int(os.environ["POWER"])
        if k==0:return self.pair(np.array([.5]))
        U,V=A[:,None]**k,B[:,None]**k
        def term(x,adj):
            return self.pair(x)-adj*self.diag(x)
        x=term((A+B-1)/(2*np.sqrt(A*B)),1-(1/U+1/V)/2)
        y=term((1+B-A)/(2*np.sqrt(B)),(1-1/V)/2)
        z=term((1+A-B)/(2*np.sqrt(A)),(1-1/U)/2)
        self.cache=(x+U*y+V*z)/(1+U+V)
        return self.cache

    def solve(self,tx,px,verbose=False):
        T=self.vals(tx); P=self.pair(px)
        cyc=self.cyc()
        Ns=len(T)+len(P)+len(cyc)
        q=self.q/400
        B=np.r_[np.full(len(tx),-self.tm),self.allowed(px)-1-self.pm,np.full(len(cyc),-1-self.pm),np.zeros(len(q))]
        A=(T,P,cyc)
        result=fast.solve(q,A,B,Ns,self.d,self.blocks,verbose)
        z=np.array(result.x)
        # Project onto the cone again before testing.
        z[:2*self.d]=np.maximum(z[:2*self.d],0)
        K=[]
        for k,(sl,C,i,j,off) in enumerate(self.blocks):
            M=np.zeros_like(C)
            M[i,j]=M[j,i]=z[sl]*off
            a,V=np.linalg.eigh(M)
            M=(V*a.clip(min=1e-13))@V.T
            z[sl]=M[i,j]/off
            K.append((C@M@C.T).ravel())
        print('solve',result.status,len(q),Ns,result.iterations,round(result.solve_time,2),'objective',round(self.q@z+1,7),'sample',np.max(T@z),np.max(P@z-self.allowed(px))+1,np.max(cyc@z)+1,flush=True)
        return z,np.concatenate(K),np.array(result.z)[:len(tx)]

    def scan(self,K,tx):
        t=np.ascontiguousarray(tx)
        out=np.empty(len(t))
        self.lib.grid(len(t),t.ctypes.data,K.ctypes.data,self.c,out.ctypes.data)
        return out

    def peaks(self,K,z,limit):
        x=self.grid
        vals=self.scan(K,x)
        vf=maximum_filter(vals.reshape([self.nx]*3),size=3).ravel()
        idx=np.flatnonzero(vals==vf)
        idx=idx[np.argsort(-vals[idx])]
        _,sub=np.unique(np.round(x[idx],3),axis=0,return_index=True)
        pts=x[idx[np.sort(sub)[:limit]]]
        return self.locate(K,np.array(pts))

    def locate(self,K,pts,threshold=.85):
        g=np.empty(3)
        A=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1.]])
        b=np.array([2*np.pi,0,0,0])
        con={'type':'ineq','fun':lambda w:b-A@w,'jac':lambda w:-A}
        box=[(math.acos(self.c),np.pi)]*3
        res=[]
        def value(y):
            x=np.cos(y)
            f=self.lib.evaluate(x.ctypes.data,K.ctypes.data,self.c,g.ctypes.data)
            return -f,np.sin(y)*g
        for w in np.arccos(pts.clip(-1,self.c)):
            f,h=value(w)
            scale=1/max(abs(f)*25,np.linalg.norm(h,np.inf),1e-9)
            def obj(y):
                v,d=value(y)
                return v*scale,d*scale
            r=minimize(obj,w,method='SLSQP',jac=True,bounds=box,constraints=con,options={'ftol':1e-12,'maxiter':45})
            if np.max(A@r.x-b)>1e-8:continue
            if value(r.x)[0]<self.tm*threshold:
                res.append(np.sort(np.cos(r.x)))
        return np.unique(np.array(res).reshape(-1,3).round(9),axis=0)

    def run(self,out,seed,steps):
        tx=mesh(self.c,max(10,self.d+2))
        px=np.r_[np.linspace(-1,.5,2*self.d+7),self.cut]
        if seed:
            a=np.load(seed)
            ax=a['tx']
            if self.trim:
                ax=ax[::max(1,len(ax)//(self.trim//2))]
            if self.weighted and self.c>=float(a['c']):
                # Keep the inner contacts at their original angles.
                _,idx=np.unique(ax.round(2),axis=0,return_index=True)
                ax=ax[idx]
            elif self.c>float(a['c']):
                ax=np.cos(np.arccos(ax.clip(-1,float(a['c'])))*np.arccos(self.c)/np.arccos(float(a['c'])))
            tx,px=np.vstack([tx,ax]),np.unique(np.r_[px,a["px"]])
        for it in range(steps+(12 if self.weighted else 0)):
            z,K,y=self.solve(tx,px)
            v=self.eval_pair@z+1-self.allowed(self.pgrid)
            idx=np.where((v[1:-1]>=v[:-2])&(v[1:-1]>=v[2:])&(v[1:-1]>-self.pm*.98))[0]+1
            x=self.pgrid[idx]+.00025*(v[idx-1]-v[idx+1])/(v[idx-1]+v[idx+1]-2*v[idx])
            vo=(self.pair(x)@z+1-self.allowed(x)).max(initial=-1)
            px=np.unique(np.r_[px,x])
            new=self.peaks(K,z,180)
            vmax=self.scan(K,new).max(initial=-1)
            print(it,'new',len(new),vmax,'pairs',len(x),vo,'total',round(time.time()-start,1),flush=True)
            idx=np.flatnonzero(y>2e-6)
            if self.trim and len(idx)>self.trim:
                idx=idx[np.argsort(y[idx])[-self.trim:]]
            tx=np.unique(np.vstack([tx[idx],new]),axis=0)
            np.savez(out,weighted=self.weighted,n=self.n,d=self.d,c=self.c,kmax=self.kmax,K=K,z=z,tx=tx,px=px)
            if self.weighted and (it+1>=steps or max(vmax,vo)<1e-4):
                break
            if vmax<-self.tm*.03 and vo<-self.pm*.5:
                w=export(out+'.npz',out+'.json')
                Path(out+".tmp").write_text(triple_input(w))
                test=subprocess.run([HERE/"bv3","--cert",out+".tmp"],capture_output=True,text=True)
                print(test.stdout.strip(),flush=True)
                if test.returncode==0:break
                pt=re.search('at=\\(([^)]*)\\)',test.stdout)
                if not pt: raise RuntimeError(test.stderr)
                xx=np.fromstring(pt[1],sep=',')[None,:]
                add=self.locate(K,xx)
                tx=np.unique(np.vstack([tx,add,xx]),axis=0)

if __name__=="__main__":
    start=time.time()
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('d',type=int)
    p.add_argument('c',type=float)
    p.add_argument('out')
    p.add_argument('--kmax',type=int,default=6)
    p.add_argument('--reg',type=float,default=.001)
    p.add_argument('--tm',type=float,default=2e-7)
    p.add_argument('--pm',type=float,default=2e-5)
    p.add_argument('--steps',type=int,default=40)
    p.add_argument('--seed')
    p.add_argument('--weighted',action='store_true')
    p.add_argument('--trim',type=int,default=0)
    args=vars(p.parse_args())
    call=[args.pop(k) for k in ('out','seed','steps')]
    BV(**args).run(*call)
