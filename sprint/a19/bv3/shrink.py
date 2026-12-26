"""Refit the nonnegative harmonic coefficients for narrower cutoffs."""
from certificate import *
from export import encode
from scipy.special import eval_gegenbauer
from scipy.optimize import linprog
import numpy as np
import sys, copy, subprocess

class Shrink:
    def __init__(self,w):
        n,d=w['dim'],w['d_bv']
        self.n,self.d,self.w=n,d,w
        self.c=float.fromhex(w['s0_hex'])
        p,N=polynomial(w)
        p-=1
        for g,a in zip(gegen(n,2*d)[1:],w['a']):
            p-=number(a)*g/g(1)
            N-=number(a)
        degree=p.degree()
        v=np.cos(np.linspace(0,np.pi,degree+1))
        u=(v+1)*(self.c+1)/2-1
        f=np.array([approx(p(dyad(x))) for x in u])
        self.F=np.polynomial.Chebyshev.fit(u,f,degree,domain=[-1,self.c])
        self.obj=np.r_[approx(N)-1,np.ones(2*d)]
        self.index=np.arange(1,2*d+1)
        self.diag=eval_gegenbauer(self.index,(n-2)/2,1.)
        self.grid=np.linspace(-1,.5,5001)
        self.P=self.raw(self.grid)

    def raw(self,x):
        return np.c_[self.F(x),eval_gegenbauer(self.index,(self.n-2)/2,x[:,None])/self.diag]

    def solve(self,c,margin=1e-6,power=None,correction=False,shift=Q(0)):
        assert c<=self.c
        T=.5/(1-c)
        g=self.raw(np.array([1-T/2,np.sqrt(T)/2,c,1/(2*np.sqrt(T))]))
        r=np.vstack([(g[0]+2*g[1])/3,(g[2]+2*g[3])/3,self.raw(np.linspace(-1,.5,91))])
        if power is not None:
            # Use an expanded grid. Replay checks all triangles independently.
            grid=np.linspace(1,T+5e-5,13)
            i,j=np.triu_indices(len(grid))
            A,B=grid[i],grid[j]
            X=self.raw((A+B-1)/(2*np.sqrt(A*B)))
            Y=self.raw((1+B-A)/(2*np.sqrt(B)))
            Z=self.raw((1+A-B)/(2*np.sqrt(A)))
            a,b=A[:,None]**power,B[:,None]**power
            if correction:
                f=polynomial(self.w,return_diagonal=True,shift=shift)[-1]
                def diag(x):
                    return np.array([approx(f(dyad(v))) for v in x])
                X[:,0]-=(1-.5/a[:,0]-.5/b[:,0])*diag((A+B-1)/(2*np.sqrt(A*B)))
                Y[:,0]-=(.5-.5/b[:,0])*diag((1+B-A)/(2*np.sqrt(B)))
                Z[:,0]-=(.5-.5/a[:,0])*diag((1+A-B)/(2*np.sqrt(A)))
            r=np.vstack([r[2:],(X+a*Y+b*Z)/(1+a+b)])
        for it in range(24):
            res=linprog(self.obj,A_ub=r,b_ub=np.full(len(r),-1-margin),options=dict(threads=1))
            assert res.success
            z=res.x
            f=self.P@z+1
            j=np.where((f[1:-1]>=f[:-2])&(f[1:-1]>=f[2:])&(f[1:-1]>-2*margin))[0]+1
            x=self.grid[j]+.00015*(f[j-1]-f[j+1])/(f[j-1]+f[j+1]-2*f[j])
            add=self.raw(x)
            if np.max(add@z+1,initial=-1)<-margin*.7: break
            r=np.vstack([r,add])
        print(self.n,c,'M',round(z@self.obj+1,7),'s',z[0],flush=True)
        return z

    def export(self,c,out):
        z=self.solve(c)
        w=copy.deepcopy(self.w)
        w['s0_hex']=float(c).hex()
        w['a']=[encode(dyad(x)) for x in z[1:]]
        s=dyad(z[0])
        def modify(x): return encode(s*number(x))
        w['b']={k:modify(x) for k,x in w['b'].items()}
        for G in w['G']:
            G['entries']=[[modify(x) for x in row] for row in G['entries']]
        check_pair(w)
        Path(out+'.tmp').write_text(triple_input(w))
        subprocess.run([HERE/'bv3','--cert',out+'.tmp'],check=True,capture_output=True)
        Path(out+'.json').write_text(json.dumps(w,separators=(',',':'))+'\n')

if __name__=='__main__':
    data=json.loads(Path(sys.argv[1]).read_text())
    w=data['caps'][0] if 'caps' in data else data
    m=Shrink(w)
    if len(sys.argv)>2:
        for i in sys.argv[3:]:
            m.export(float(i),sys.argv[2]+i)
    else:
        for i in range(1,round((m.c-.5)*1000)+1):
            m.solve(.5+i/1000)
