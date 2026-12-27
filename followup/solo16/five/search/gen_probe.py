"""Find a dual test for the short-line generation criterion."""
from even_probe import *
from math import comb,factorial
from pathlib import Path
import json,sys
def find(d=15,b=9.85,sc=4.,D=30.,margin=1.e-6,goal=1600,steps=28):
    sig=(-1.)**np.arange(d+1)
    target=sig*(2*np.pi/sc)**8/D-1.
    F=2*np.exp(-2*sc)*lag(16,d,np.array([4*sc]))[0]
    lim=4*d+115
    def coeff(X):
        B=lag(16,d,abs(X))
        neg=X<0
        B[neg]*=sig
        B[~neg]*=-1
        return B/np.max(abs(B),axis=1)[:,None]
    X=np.r_[-np.linspace(b**.5,lim**.5,7*d)**2,-np.geomspace(lim,5000,50),np.linspace((4*sc)**.5,lim**.5,10*d)**2,np.geomspace(lim,5000,50)]
    for it in range(steps):
        A=coeff(X)
        res=linprog(target,A_ub=np.vstack([A,-sig]),b_ub=np.r_[np.full(len(X),-margin),-margin],A_eq=F[None,:],b_eq=[1.],bounds=(None,None),method='highs-ipm',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10,'ipm_optimality_tolerance':1e-11})
        if not res.success:print(res.message);return
        z=res.x
        e=[]
        for sign,lo in [(-1,b),(1,4*sc)]:
            Y=np.linspace(lo**.5,lim**.5,d*75)
            def v(Y):return coeff(sign*Y**2)@z
            f=v(Y)
            ix=np.nonzero((f[1:-1]>=f[:-2])&(f[1:-1]>=f[2:]))[0]+1
            U=Y[ix]
            delta=Y[1]-Y[0]
            for j in range(6):
                l,m,r=v(np.r_[U-delta,U,U+delta]).reshape(3,-1)
                U+=delta*np.clip(.5*(l-r)/np.minimum(l+r-2*m,-1.e-30),-1.,1.)
                delta*=.2
            peaks=v(U)
            e.extend(sign*U[peaks>-.3*margin]**2)
        if not len(e):break
        X=np.r_[X,e]
    print(d,b,sc,'its',it,'bound',res.fun,'objective sign',z@sig,flush=True)
    return z
def tryit(z,cut,D,folder):
 from bridge_check import affine,asints,negexp,PI,Q
 from even_check import need,polynomials,positive_ray,evaluate
 d=len(z)-1
 for m in (21,26,32,36,41):
    c=np.rint(z*2.**m).astype(np.int64).tolist()
    p,h=polynomials(c)
    try:
        g=positive_ray(asints(affine([-x for x in h],cut,1)))
        f=positive_ray(affine(p,16,1))
        a=h[0]*Q(355,226)**8/D
        b=evaluate(p,16)*2*negexp(8)[0]
        goal=(a-p[0])/b
        need(0<goal<3000 and h[0]>0)
        print('degree',d,'m',m,'value',float(goal),'tables',f,g,c,flush=True)
        (Path(folder)/('gen%d.json'%d)).write_text(json.dumps(c)+'\n')
        return
    except ArithmeticError: continue
if __name__=="__main__":
 from fractions import Fraction as Q
 for j in map(int,sys.argv[1:]):
    b=Q(986*j,10**4);D=Q(159,5)
    folder=Path("coef%d"%j);folder.mkdir(exist_ok=True)
    for d in (15,19,23,27,31,37,43):
        try:tryit(find(d,b=float(b),D=float(D),margin=1.e-6),b,D,folder)
        except Exception as e:print(e)
