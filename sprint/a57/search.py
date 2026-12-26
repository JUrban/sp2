"""Untrusted searches for interlacing rows, longitudinal profile and support sizes."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import comb
from check import check,read_rows,cases
from mixed import cases_mix, verify
import mpmath as mp
mp.mp.dps=35
def val(*params,info=False):
    a=params[::2]; b=params[1::2]
    A=[x*(1+x) for x in a]
    B=[x*(1+x) for x in b]
    R=[mp.fprod([(x-y) for y in B])/mp.fprod([(x-y) for y in A if y!=x]) for x in A]
    F=[mp.sqrt(x)/(1+2*y)*r for x,y,r in zip(A,a,R)]
    h=[mp.log1p(1/x) for x in params]
    Z=1-2*sum(F)
    grad=[]
    for j,x in enumerate(params):
        if j%2:
            d=sum(f/(B[j//2]-s) for f,s in zip(F,A))
            grad.append(-h[j]-(1+2*x)*d/Z)
        else:
            i=j//2
            d=F[i]*((1/A[i]-4/(1+4*A[i]))/2+sum(1/(A[i]-y) for y in B))
            d+=sum((f+F[i])/(s-A[i]) for f,s in zip(F,A) if s!=A[i])
            grad.append(h[j]-(1+2*x)*d/Z)
    if not info: return tuple(grad)
    U=sum((1-2*(j%2))*(mp.log1p(x)+x*h[j]) for j,x in enumerate(params))
    rate=-(U+mp.log(Z/2)/2)/mp.log(2)
    if info==2: return -rate*mp.log(2),grad
    T=sum(f*y*y for f,y in zip(F,h[::2]))/(2*Z)
    print(len(a),[float(x) for x in params])
    print("rate",float(rate),"Z",float(Z),"T",float(T),"gap",float(mp.log(2*mp.pi/mp.e,2)/2-rate))
    print("edges",[float(x) for x in F])
    # Asymptotic scale only. These guesses are not bounds.
    for y in [.6043,.60439,.6044,.6044004,.6044005]:
        if rate>y: print(y, int((mp.mpf('2.33810741')/((rate-y)*mp.log(2)))**1.5*mp.sqrt(T)))

def suggest_rows():
    points=[
        [.18749728,.02078457,.00154112],
        [.302871516,.05272735,.009250508,.001253981,.00009628065],
        [.406750784,.0873984475,.0210533494,.00468066591,.000869999312,.000119551889,.00000920357908],
        [.501533406,.122236272,.0350463919,.00988635162,.00256597023,.00058323959,.000109078305,.0000150115347,.00000115598011]
    ]
    def objective(x):
        z=[mp.exp(float(t)) for t in x]
        f,g=val(*z,info=2)
        return float(f),np.array([float(i*j) for i,j in zip(z,g)])
    for p in range(2,10):
        x=points[p-2] if p<=5 else x
        if p>5:
            res=minimize(objective,np.log(np.asarray(x,float)),jac=True,method="BFGS",options={"gtol":1e-14,"maxiter":5000})
            x=np.exp(res.x)
            print(res.message,res.nit,x)
        z=mp.findroot(val,tuple(x),tol=mp.mpf(10)**-24,maxsteps=20,verify=False)
        val(*z,info=True)
        print("grad",float(max(map(abs,val(*z)))))
        if max(map(abs,val(*z)))>1e-12:break
        if p>=5:
            z=list(z)
            x=[z[i]*(z[i]/prev[i])**.8 for i in range(len(prev)-2)]+[z[i]*(z[i]/prev[i])**.9 for i in [-6,-5,-4,-3,-2,-1]]
            x[0]=z[0]*2-prev[0]
            x[1]=z[1]*2-prev[1]

        prev=list(z)


def suggest_profile(b=7,k=12):
    x,w=np.polynomial.legendre.leggauss(40)
    x=(x+1)*.5
    w=w*.5
    j=np.arange(k)
    M=comb(k,j)*x[:,None]**(j+1)*(1-x[:,None])**(k-j)
    d=M*((j+1)/x[:,None]-(k-j)/(1-x[:,None]))
    A=M.T@(w[:,None]*M)
    B=d.T@(w[:,None]*d)/b**2+M.T@((w*x*b)[:,None]*M)
    def f(y):
        z=np.r_[1.,y]
        d=z@A@z
        lam=z@B@z/d
        grad=2*(B-lam*A)@z/d
        return lam,grad[1:]
    opt=minimize(f,np.exp(-((j[1:]/k)*b/2)**2),jac=True,bounds=[(0,1)]*(k-1),method="SLSQP",options={"ftol":1e-14,"maxiter":500})
    print("profile",b,k,opt.fun,np.rint(1e5*np.r_[1,opt.x,0]).astype(int))
def suggest_widths():
    rows=read_rows()
    for n,p,rate,length,widths in cases:
        row=rows[p]
        start=np.r_[length,widths]
        def score(y):
            v=start*np.exp(y)
            try:return float(check(n,rate,row,v[0],v[1:])[0])
            except AssertionError:return 1e5
        opt=minimize(score,np.zeros_like(start),method='BFGS',options={'gtol':.0001})
        print("widths",n,p,np.rint(np.exp(opt.x)*start).astype(int),opt.fun)

def suggest_radii():
    for n,p,rate,length,widths,radii,halfwidths in cases_mix:
        start=np.asarray(radii,float)
        def score(y):
            v=start*np.exp(y)
            try:return float(verify(n,p,rate,length,widths,v,halfwidths)[0])
            except AssertionError:return 1e5
        opt=minimize(score,np.zeros_like(start),method='BFGS',options={'gtol':.0001})
        print("radii",n,p,np.round(np.exp(opt.x)*start,3),opt.fun)

if __name__=="__main__":
    suggest_profile()
    suggest_rows()
    suggest_widths()
    suggest_radii()
