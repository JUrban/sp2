"""Optional exploratory fit for the polygon. Reads no computed proof results."""
import gain
from gain import *
def budget(v,x,params):
    aa=x+1j*v
    zeta=np.sqrt(1+aa*aa)
    j=zeta-aa
    t=zeta/(a+np.sqrt(a*a-zeta*zeta))
    W=.5+np.log(t)/(1j*pi)
    xi=1j*t
    Z=1j*W/(W-1)*(1+xi)/(1-xi)
    E=np.real(np.log(1+(2*W-1)*xi)-np.log(1-xi)-2*xi*(W+1j/pi)-2*xi**3*(W+1j/(3*pi))/3)
    L=E+.5*np.log(1-((abs(Z)-1)/abs(Z-1j))**2)
    return np.minimum(1.05,1+(L*a/c-zeta.real-poly(j,params))/np.maximum(x,1e-10))
gain.rhs2=budget
def go(k,L,params,tag):
    vs=V*k
    xs=np.maximum(0,np.minimum(X*k*L,geom2(vs)-.00002))
    xs=np.minimum(xs,np.sqrt(.359-vs**2))
    try:propose(vs,xs,params,tag)
    except RuntimeError as err: print(err,flush=True)
if __name__=="__main__":
    params=(.00148,.0002,.000037)
    for k,L in [(1,1.02),(1,1.04),(1.01,1.01),(1.015,1),(1.02,1.01),(1.025,1.02),(1.04,.98)]:
        go(k,L,params,'../../../scratch/fit'+str(k)+'_'+str(L))
