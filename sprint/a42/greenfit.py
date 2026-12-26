"""Generate candidate slit-potential coefficients by Chebyshev collocation."""
import numpy as np
from scipy.optimize import brentq,minimize
from math import *

def basis(Z,n):
    t=np.sqrt(Z*Z-1+0j)
    u=Z+np.where(np.abs(Z+t)<1,t,-t)
    return np.column_stack([-np.log(np.abs(u))]+[-(u**(2*j)).real/(2*j) for j in range(1,n)])

def fit(d,x=.62,radius=.64,n=24,show=False):
    r=(1+hypot(d,1)-d)/4
    c=(d-1)/2
    z=np.cos(np.pi*(np.arange(n)+.5)/(2*n))
    A=basis(z,n)-basis(z-2j*r/radius,n)
    b=np.log(np.hypot(r,radius*z))
    f=np.linalg.solve(A,b)
    M=basis(np.array([-1j*(x-r)/radius]),n)-basis(np.array([-1j*(x+r)/radius]),n)
    val=-2*np.log1p(c/(2*x))-(M@f)[0]
    if show:
        z=np.linspace(0,1,10001)
        T=basis(z,n)-basis(z-2j*r/radius,n)
        print(d,x,radius,n,val,'err',np.abs(T@f-np.log(np.hypot(r,radius*z))).max())
        print(' '.join(f'{a:.13g}' for a in f))
    return val
if __name__=="__main__":
    def fitD(ar):return brentq(lambda D:fit(D,*ar),2,2.1)
    result=minimize(lambda t:-fitD(t),[.62,.64],bounds=[(.5,.8),(.55,.7)],tol=1e-10)
    print(result.x,-result.fun)
    for n in (12,18,24):fit(2.0272,.62,.64,n,True)
