"""Refit the BV pair polynomial against unused angular coefficients."""
from variance import *
from fit import kernel
from weighted_fit import candidate,power_for
from shrink import Shrink
from scipy.special import eval_gegenbauer
from scipy.optimize import linprog
import numpy as np

def solve(m,w,scale,margin=3e-6,floor=.00001,power=None,corrected=False):
    X,Y,cc=kernel(w)
    n=m.n
    xcut=.5*(1-float(X[-1]))-1e-5
    vals=np.array(list(map(float,cc)))
    i=np.arange(len(vals));v=(n-2)/2
    fac=vals/eval_gegenbauer(i,v,1.)
    def allowance(x,i=i,v=v):
        return np.where(x<xcut,-scale*(eval_gegenbauer(i,v,x[:,None])@fac),0.)
    r=np.r_[np.linspace(-1,.5,301),xcut]
    grid=np.linspace(-1,.5,6001)
    G,A=m.raw(grid),allowance(grid)
    cyc=np.empty((0,len(m.obj)))
    if power is not None:
        gridt=np.linspace(1,.5/(1-m.c)+.0001,18)
        i,j=np.triu_indices(len(gridt))
        t,h=gridt[i],gridt[j]
        P=m.raw((t+h-1)/(2*np.sqrt(t*h)))
        L=m.raw((1+h-t)/(2*np.sqrt(h)))
        R=m.raw((1+t-h)/(2*np.sqrt(t)))
        u,v=t[:,None]**power,h[:,None]**power
        if corrected:
            d=trivar.diagonal(m.w)
            gridx=np.cos(np.linspace(0,np.pi,d.degree()+1))
            gx=(gridx+1)*(m.c+1)/2-1
            dy=np.array([approx(d(dyad(x))) for x in gx])
            diag=np.polynomial.Chebyshev.fit(gx,dy,d.degree(),domain=[-1,m.c])
            P[:,0]-=diag((t+h-1)/(2*np.sqrt(t*h)))*(1-.5*(t**(-power)+h**(-power)))
            L[:,0]-=diag((1+h-t)/(2*np.sqrt(h)))*.5*(1-h**(-power))
            R[:,0]-=diag((1+t-h)/(2*np.sqrt(t)))*.5*(1-t**(-power))
        cyc=(P+u*L+v*R)/(1+u+v)
    for it in range(24):
        b=allowance(r)-1-margin
        res=linprog(m.obj,A_ub=np.vstack([m.raw(r),cyc]),b_ub=np.r_[b,np.full(len(cyc),-1-margin)],bounds=[(floor,None)]+[(0,None)]*(len(m.obj)-1),options=dict(threads=1))
        assert res.success
        z=res.x
        f=G@z+1-A
        j=np.where((f[1:-1]>=f[:-2])&(f[1:-1]>=f[2:])&(f[1:-1]>-2*margin))[0]+1
        x=grid[j]+.000125*(f[j-1]-f[j+1])/(f[j-1]+f[j+1]-2*f[j])
        add=m.raw(x)
        if np.max(add@z+1-allowance(x),initial=-1)<-margin*.7:break
        r=np.r_[r,x]
    return z,xcut

if __name__=="__main__":
 for n in (10,11,12):
    path=f'seeds/s{n}_.55_12_p.json'
    w=json.loads(Path(path).read_text());m=Shrink(w)
    refw=ref.read(A09/f'certificates/d{n}.json')
    for s in [0,.5,1,1.3,1.5,1.7,2]:
        z,xcut=solve(m,refw,s)
        N=z@m.obj+1
        a=candidate(m,m.c,z,5e-6*.5*z[0]/3)
        print(n,s,round(xcut,3),round(N,5),round(z[0],5),power_for(a),flush=True)
