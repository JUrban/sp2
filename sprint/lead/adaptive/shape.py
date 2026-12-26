"""Explore the boundary and bank budget numerically."""
from probe import *
from scipy.optimize import linprog
from math import pi
import warnings
warnings.filterwarnings('ignore', 'Unrecognized options detected')
def stages(v,x,c=13.23,amp=0.0,approx=False):
    a=x+1j*v
    z=np.sqrt(1+a*a)
    j=z-a
    Q=1+x*x-v*v
    u=-np.angle(z)/pi
    y=2.135625-np.log(abs(z))/pi
    if not approx:
        extra=np.where(v>0,amp*(j-j**3).real/(x+1e-18),0)
        return 1-c*x*v*v/(Q+x*x*v*v)**2-extra
    t=np.exp(-pi*y)
    W=.5+u+1j*y
    xi=np.exp(1j*pi*W)
    Z=1j*W/(W-1)*(1+xi)/(1-xi)
    E=np.real(np.log(1+(2*W-1)*xi)-np.log(1-xi)-2*xi*(W+1j/pi)-2*xi**3*(W+1j/(3*pi))/3)
    L=E+.5*np.log(1-((abs(Z)-1)/abs(Z-1j))**2)
    return 1+(L*np.cosh(pi*2.135625)/.3124226-z.real-amp*(j-j**3).real)/np.maximum(x,1e-5)
def quick(v,x,b,t,c=13.23,amp=0.0,approx=False):
    g=stages(v,x,c,amp,approx)
    A=kernel(v,x,b,t)
    test=np.r_[np.arange(len(v))[::6],len(v)-1]
    for _ in range(30):
        res=linprog(-np.ones(len(b)),A[test],g[test],method='highs',options={'threads':1})
        if not res.success:raise RuntimeError(res.message)
        err=A@res.x-g
        if max(err)<2e-7:break
        test=np.unique(np.r_[test,np.nonzero(err>1e-7)[0][::2]])
    return res.x,max(err)
def run(V,X,c=13.23,amp=0.0,approx=False,save=''):
    v=np.linspace(.00001,V[-1],1051)
    x=np.interp(v,V,X)
    B=np.linspace(.025,V[-1]-.008,28)
    T=np.linspace(.185,.935,6)[:,None]*np.interp(B,v,x)
    bs=np.r_[b,np.broadcast_to(B,T.shape).ravel()]
    ts=np.r_[t*np.interp(b,V,X)/np.interp(b,globals()['V'],globals()['X']),T.ravel()]
    d,err=quick(v,x,bs,ts,c,amp,approx)
    score=1+4*sum(d)+amp
    if save:
        P=np.c_[bs,ts,d][d>1e-9]
        np.savez(save,vertices=np.c_[V,X],terms=P)
    print(c,amp,approx,score,err,flush=True)
    return score
if __name__=="__main__":
    for amp in [.0015]:
        run(V,X,amp=amp,approx=True)
    for k in [.96,1.02,1.04,1.06,1.08,1.10,1.12,1.15,1.2]:
        v=V*k
        x=np.minimum(X*k,geom(v))
        run(v,x,amp=.0016,approx=True)

