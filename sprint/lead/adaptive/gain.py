"""Numerical design of a height-dependent tilt. Not used in the proof."""
from shape import *
from math import cosh
Y0=2.135625
c=.3124226
a=cosh(pi*Y0)
def lower(y):
    t=np.exp(-pi*y)
    return (1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3-np.log1p(t*t)/(4*t)+np.log1p(-2*y*t)/(2*t)+y)
def poly(j,params):
    k,l,h=params
    return (k*(j-j**3)+l*(2*j-3*j**3+j**5)+h*(5*j-9*j**3+5*j**5-j**7)).real
def amp(params):
    return params[0]+2*params[1]+5*params[2]
def bank(params):
    y=np.linspace(.00001,.99999,200000)
    return np.min(lower(np.arccosh(a/np.sqrt(1-y*y))/pi)/c-1-4*y*y*sum(k*(4*y*y)**i for i,k in enumerate(params)))
def rhs2(v,x,params):
    z=x+1j*v
    zeta=np.sqrt(1+z*z)
    j=zeta-z
    Q=1+x*x-v*v
    P=(1-abs(zeta)**4)
    y=Y0-np.log(abs(zeta))/pi
    t=np.exp(-pi*y)
    u=abs(np.angle(zeta))/pi/.99999
    loss=1.00001*((y*y+.25)**-1-6.21*t)*np.sqrt((y*y+.25+.04**2)*(1+t*t))/(1-5*t)
    E=.0045+loss**2/(2*(1-(loss*.04)**2))
    reserve=(lower(y)/c-1)*np.sqrt(Q)*.99999
    return np.minimum(1.05,1+(reserve-(E*a/c-.493*np.sqrt(Q)*pi**2)*u*u-poly(j,params))/np.maximum(x,1e-10))
def solve(v,x,bs,ts,params):
    g=rhs2(v,x,params)
    A=kernel(v,x,bs,ts)
    test=np.r_[np.arange(len(v))[::9],len(v)-1]
    for _ in range(30):
        res=linprog(-np.ones(len(bs)),A[test],g[test],method='highs',options={'threads':1})
        if not res.success:raise RuntimeError(res.message)
        err=A@res.x-g
        if max(err)<2e-7:break
        test=np.unique(np.r_[test,np.nonzero(err>1e-7)[0][::2]])
    return res.x,max(err)
def geom2(v):
    r=np.zeros_like(v)
    u=1+r
    for _ in range(33):
        a=(r+u)/2
        x=a*v
        p=2*(1-a*a)-v*v*(1+a*a)**2
        Q=1+x*x-v*v
        U=x*v/(Q*pi*.99999)
        mask=(.99999*p*(1+p*v*v/2+(p*v*v)**2/3)*(Q+x*x*v*v)>(.962-.66*U)*a)&(x*v < .04*pi*Q*.99999)
        r,u=np.where(mask,a,r),np.where(mask,u,a)
    return r*v
def propose(vs,xs,params,save=''):
    assert bank(params)>0,bank(params)
    v=np.linspace(.00001,vs[-1],1501)
    x=np.interp(v,vs,xs)
    B=np.linspace(.018,vs[-1]-.009,35)
    T=np.linspace(.125,.96,8)[:,None]*np.interp(B,v,x)
    bs=np.r_[b,np.broadcast_to(B,T.shape).ravel()]
    ts=np.r_[t*np.interp(b,vs,xs)/np.interp(b,V,X),T.ravel()]
    d,err=solve(v,x,bs,ts,params)
    score=1+4*sum(d)+amp(params)
    if save:
        P=np.c_[bs,ts,d][d>1e-9]
        np.savez(save,vertices=np.c_[vs,xs],terms=P,params=params)
    print(save,params,bank(params),score,err,flush=True)
    return score
if __name__=="__main__":
    params=(.00148,.0002,.000037)
    for k in (1,1.015,1.025):
        vs=V*k
        for L in (1.,1.02,1.04):
            xs=np.maximum(0,np.minimum(X*k*L,geom2(vs)-.00002))
            propose(vs,xs,params,'../../../scratch/pr'+str(k)+'_'+str(L))
