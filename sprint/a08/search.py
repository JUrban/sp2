"""Optional numerical discovery of the global certificate.

Run search.py with NumPy and SciPy. It writes candidate.json in this directory.
Only verify_global.py can certify the output. LP iterates may vary by platform.
"""

import numpy as np
from numpy.polynomial import Chebyshev,Polynomial
from scipy.optimize import linprog
from math import comb,pi
import json
from pathlib import Path
from functools import reduce
from itertools import product
OUT=Path(__file__).parent
B=.181
A=8+24*B
def k(t):
    q=(t+2)/3
    r=np.sqrt(q)
    j=(np.arctan(r)-r/(1+q))/(2*r**3)
    return 1-6*A*j/pi**2+3*B/pi/r**3
def deriv(t):
    return np.imag(k(t+1e-14j))*3e14
P=Chebyshev.interpolate(k,12).convert(kind=Polynomial)
t=np.linspace(-1,1,10001)
print("max derivative error",np.max(abs(P.deriv()(t)*3-deriv(t))))
eps=.000125
def lower(s,q):
    # approximate the chordal bound used in the verification
    B5=[1.996757371,-5.881424652,10.477724564,-12.098329221,7.966171489,-2.213187893]
    W5=[1,-1.121348973,1.083754507,-.918558174,.5501063,-.15469482]
    w=Polynomial(W5)(s)*(1-s)**3
    j=sum(a*comb(n,i)*q**(n-i)*s**i/(i+1)*sum((-1)**l*comb(i+1,l)/(2*n-2*i+3+2*l) for l in range(i+2)) for n,a in enumerate(B5) for i in range(n+1))
    return 6*A/pi**2*j+3*B/pi*(w/(q-s)**1.5-q**-1.5)/s


def angular(G):
    # exact moments of 3q-2 via integration of powers
    def avg(poly):
        return {(i,j,n-j-i):a*comb(n-i,j)/(n+1)*sum((-1)**l*comb(j,l)/(2*(n-j-i+l)+1) for l in range(j+1)) for n,a in enumerate(poly) for i in range(n+1) for j in range(n+1-i)}
    polys=[avg(p) for p in [P.coef,*G]]
    def evaluate(s,m,t,r):
        b,c,d=2*m-1,(3*t-1)/2,1-1.2*r
        # tensor product powers
        powers=[np.stack([v**i for i in range(13)]) for v in (b,c,d)]
        res=0
        for n,f in enumerate(polys):
            res+=s**n*sum(a*powers[0][i]*powers[1][j]*powers[2][k] for (i,j,k),a in f.items())
        return res
    e0=evaluate(0.,0.,0.,0.)
    def score(s,m,t,r):
        return evaluate(s,m,t,r)-e0-eps*(m/3+t/6+r/15)
    return score
# Multipliers for delta1, delta2, delta3, slack1, slack2, slack3
shape=[(0,4,3,3),(0,0,4,3),(0,0,0,3),(3,3,1,1),(1,3,3,1),(1,1,3,3)]
def evaluate_basis(x):
    """Weighted deletion polynomials and face inequalities at test points."""
    s,m,t,r=x
    def bern(n,i,v):
        return comb(n,i)*v**i*(1-v)**(n-i)
    def terms(dims):
        return [reduce(np.multiply,(bern(n,i,v) for n,i,v in zip(dims,indices,x))) for indices in product(*(range(1+n) for n in dims))]
    b,c,d=(4+2*m)/3,(3+t)/2,2-.4*r
    def chord(x,y,m,h):
        u=m/2*((2-x)*(1-h)+(y-(2-2/m)))
        return m/2*(1+u+u*u)
    d1=(2-1*(2-b)-chord(b,1+s,2,.708)*(4*b-4-b*(1+s)))*s-(2-b)*m
    d2=(2-2*(2-c)-chord(c,b,3,.578)*(4*c-4-c*b))*(s+m)-2*(2-c)*t
    d3=(2-3*(2-d)-chord(d,c,4,.5)*(4*d-4-d*c))*(s+m+t)-3*(2-d)*(1-r)
    sl1=3*m-(2+m)*s
    sl2=4*t-(3+t)*m
    sl3=5*(1-r)-(5-r)*t
    return np.stack([f*z for dims,f in zip(shape,[d1,d2,d3,sl1,sl2,sl3]) for z in terms(dims)]+[s+m+t+r],axis=1)
def conversion(n):
    v=(1-np.cos(np.linspace(0,np.pi,n+1)))*.5
    basis=np.stack([comb(n,i)*v**i*(1-v)**(n-i) for i in range(n+1)],axis=1)
    return v,np.linalg.inv(basis)
def transform(t,m,axis):
    return np.moveaxis(np.tensordot(m,t,axes=(1,axis)),0,axis)
def power(m,n):
    return np.array([[comb(i,j)/comb(m,j) for j in range(n+1)] for i in range(m+1)])
def elevate(m,n):
    p=np.array([[comb(n,j)*comb(m-n,i-j)/comb(m,i) if i>=j else 0 for j in range(n+1)]for i in range(m+1)])
    return p
def subdivide(n):
    return np.array([[comb(i,j)*2.**(-i) for j in range(n+1)]for i in range(n+1)])
DIMS=[6,12,12,12]
def get_arr(G):
    """Convert each linear-program term to a tensor of Bernstein coefficients."""
    small=[4,7,7,6]
    arr=np.array(np.meshgrid(*(conversion(n)[0] for n in small),indexing='ij')).reshape(4,-1)
    M=evaluate_basis(arr).reshape(*[n+1 for n in small],-1)
    for i,n in enumerate(small):
        M=transform(M,elevate(DIMS[i],n)@conversion(n)[1],i)
    def avg(poly):
        return {(i,j,n-j-i):a*comb(n-i,j)/(n+1)*sum((-1)**l*comb(j,l)/(2*(n-j-i+l)+1) for l in range(j+1)) for n,a in enumerate(poly) for i in range(n+1) for j in range(n+1-i)}
    polys=[avg(p) for p in [P.coef,*G]]
    rhs=np.zeros(M.shape[:4])
    for n,f in enumerate(polys):
        for (i,j,k),a in f.items():rhs[n,i,j,k]=a
    for axis,(n,(a,b)) in enumerate(zip(DIMS,[(0,1),(-1,2),(-.5,1.5),(1,-1.2)])):
        T=power(n,n)@np.array([[comb(i,j)*a**(i-j)*b**j if i>=j else 0 for i in range(n+1)]for j in range(n+1)])
        rhs=transform(rhs,T,axis)
    rhs-=rhs[0,0,0,0]
    for i,w in enumerate([0,1/3,1/6,1/15]):
        idx=[1]*4;idx[i]=DIMS[i]+1
        rhs-=eps*w*np.linspace(0,1,DIMS[i]+1).reshape(idx)
    return np.concatenate([M,rhs[...,None]],axis=-1)

def viol(arr,x,maxdepth=16,minimum=1.e-7):
    """Select new LP constraints from a floating-point subdivision."""
    gap=arr@np.r_[x,-1.]
    mats=[subdivide(n) for n in DIMS]
    ident=[np.eye(n+1) for n in DIMS]
    best=[]
    def descend(gap,ss,depth=0):
        index=np.unravel_index(gap.argmax(),gap.shape)
        v=gap[index]
        if v<minimum or len(best)>350:return
        corner=all(i==0 or i==n for i,n in zip(index,DIMS))
        if corner or depth>=maxdepth:
            best.append((v,[z[i] for i,z in zip(index,ss)]))
            return
        i=depth%4
        mat=mats[i]
        for m in (mat,mat[::-1,::-1]):
            descend(transform(gap,m,i),ss[:i]+[m@ss[i]]+ss[i+1:],depth+1)
    descend(gap,ident)
    if not best:return None
    r=[np.array([v[1][i] for v in best]) for i in range(4)]
    out=np.empty((len(best),arr.shape[-1]))
    for i in range(0,len(best),20):
        rows=np.einsum("bi,bj,bk,bl->bijkl",*[a[i:i+20] for a in r]).reshape(-1,np.prod(arr.shape[:-1]))
        out[i:i+20]=rows@arr.reshape(-1,arr.shape[-1])
    assert np.max(abs(out@np.r_[x,-1.]-np.array([z[0] for z in best])))<1e-8
    return out,np.array([a@np.linspace(0,1,a.shape[1]) for a in r])

ns=6
nq=12
Gsize=ns*nq
M1=np.column_stack([np.pad(Chebyshev.basis(i,domain=[0,1]).convert(kind=Polynomial).coef,(0,ns-i-1)) for i in range(ns)])
M2=np.column_stack([np.pad(Chebyshev.basis(i).convert(kind=Polynomial).coef,(0,nq-i-1)) for i in range(nq)])
def coeffs(v):
    return M1@v.reshape(ns,nq)@M2.T

def angular_arr():
    """Add the columns for the unknown coefficients of the radial polynomial."""
    arr=get_arr([])
    # G = sum a_ij T_i(2s-1) T_j(3q-2)
    a=np.zeros((13,13,13,nq))
    for n in range(nq):
        for i in range(n+1):
            for j in range(n-i+1):
                k=n-i-j
                a[i,j,k]=M2[n]*comb(n-i,j)/(n+1)*sum((-1)**l*comb(j,l)/(2*(k+l)+1) for l in range(j+1))
    for axis,(b,c) in enumerate([(-1,2),(-.5,1.5),(1,-1.2)]):
        T=power(12,12)@np.array([[comb(i,j)*b**(i-j)*c**j if i>=j else 0 for i in range(13)]for j in range(13)])
        a=transform(a,T,axis)
    S=power(DIMS[0],ns)[:,1:]@M1
    V=np.einsum("ab,cder->acdebr",-S,a).reshape(*arr.shape[:4],Gsize)
    return np.concatenate([V,arr],axis=-1)

def nodes(n):
    return (.5-.5*np.cos(np.linspace(0,np.pi,n)))*(1-2e-6)+1e-6

def radial_data(n,m):
    q,s=[i.ravel() for i in np.meshgrid(nodes(n)*2/3+1/3,nodes(m))]
    s=s*q
    rhs=lower(s,q)-.0018
    a=np.polynomial.chebyshev.chebvander(2*s-1,ns-1)
    b=np.polynomial.chebyshev.chebvander(3*q-2,nq-1)
    return np.einsum("ij,ik->ijk",a,b).reshape(len(q),-1),np.minimum(rhs,8.)

def g_basis(points):
    s,m,t,r=points
    b,c,d=2*m-1,(3*t-1)/2,1-1.2*r
    S=(s[:,None]**np.arange(1,ns+1))@M1
    Q=np.array([sum(b**i*c**j*d**(n-i-j)*comb(n-i,j)/(n+1)*sum((-1)**l*comb(j,l)/(2*(n-i-j+l)+1) for l in range(j+1)) for i in range(n+1) for j in range(n-i+1)) for n in range(nq)]).T@M2
    return np.einsum("ij,ik->ijk",-S,Q).reshape(len(s),Gsize)

def fit(depth):
    """Simultaneously fit the radial polynomial and the six price blocks."""
    arr=angular_arr()
    score=angular([])
    grid=np.array([0,.04,.16,.4,.7,1])
    points=np.array(np.meshgrid(grid,grid,grid,grid)).reshape(4,-1)[:,1:]
    mat=np.column_stack([g_basis(points),evaluate_basis(points)])
    rhs=score(*points)
    trial=np.random.default_rng(42).random((4,40))
    for (x,y) in zip(trial.T,np.column_stack([g_basis(trial),evaluate_basis(trial),score(*trial)])):
        r=arr
        for v,n in zip(x,DIMS):
            r=np.tensordot([comb(n,i)*v**i*(1-v)**(n-i) for i in range(n+1)],r,axes=(0,0))
        assert np.max(abs(r-y))<1e-6,np.max(abs(r-y))
    cost=np.full(mat.shape[1],1e-6);cost[-1]=-1
    bounds=[(-5.,5.)]*Gsize+[(0,2)]*(len(cost)-1-Gsize)+[(None,.000035)]
    M,h=radial_data(182,144)
    tmp,v=radial_data(21,13)
    gridradial=np.vstack([tmp,-tmp]);gridrhs=np.r_[v,np.full_like(v,-.1)]
    radial,rad_rhs=gridradial.copy(),gridrhs.copy()
    for i in range(15):
        radarr=np.pad(radial,((0,0),(0,mat.shape[1]-Gsize)))
        res=linprog(cost,A_ub=np.vstack([mat,radarr]),b_ub=np.r_[rhs,rad_rhs],bounds=bounds,method="highs-ipm", options={"run_crossover":"off"})
        assert res.success
        vals=M@res.x[:Gsize]
        err=max(max(vals-h),.10-min(vals))
        print("LP",i,res.x[-1],len(rhs),len(rad_rhs),err,flush=True)
        if res.x[-1]<0:
            for k in abs(res.ineqlin.marginals[:len(rhs)]).argsort()[-8:]:print("active",k,points[:,k],round(rhs[k],6),round(mat[k,-1],6),round(res.ineqlin.marginals[k],5))
            break
        x=res.x.copy();x[-1]*=.20
        cuts=viol(arr,x,maxdepth=depth)
        print("cuts",0 if cuts is None else len(cuts[0]))
        if cuts is None and err<.0004:break
        if i>=1:
            kk=np.argsort(res.slack[len(rhs)+len(gridrhs):])[:250]+len(gridrhs)
            radial,rad_rhs=np.vstack([gridradial,radial[kk]]),np.r_[gridrhs,rad_rhs[kk]]
            keep=np.argsort(res.slack[:len(rhs)])[:950]
            mat,rhs=mat[keep],rhs[keep]
            points=points[:,keep]
        def bad(y):
            idx=y.argsort()[-50:]
            return idx[y[idx]>.0001]
        hi,lo=bad(vals-h),bad(.10-vals)
        radial=np.vstack([radial,M[hi],-M[lo]])
        rad_rhs=np.r_[rad_rhs,h[hi],np.full(len(lo),-.10)]
        if cuts is not None:
            cuts,q=cuts
            points=np.concatenate([points,q],axis=1)
            mat=np.concatenate([mat,cuts[:,:-1]],axis=0)
            rhs=np.concatenate([rhs,cuts[:,-1]])
    return dict(order=2, B=B, G=np.round(coeffs(res.x[:Gsize]),11).tolist(),
                P=P.coef.tolist(), eps=eps,
                multipliers=np.round(res.x[Gsize:-1],11).tolist(), shape=shape)


def repair(data):
    """Freeze the radial bound and minimize the L1 change to the multipliers."""
    arr=get_arr(data["G"])
    initial=np.array(data["multipliers"])
    x=initial.copy()
    cost=np.ones(2*len(x))
    bounds=[(0,None)]*len(x)+[(0,v) for v in x]
    matrix=np.empty((0,len(x)));rhs=np.empty(0)
    for i in range(60):
        out=viol(arr,np.r_[x,1e-5],maxdepth=16,minimum=1.e-9)
        if out is None:break
        cuts,z=out
        print(i,len(cuts),z[:,0],np.max(cuts[:,:-2]@x-cuts[:,-1]))
        a=cuts[:,:-2];b=cuts[:,-1]-2e-5*cuts[:,-2]
        matrix=np.vstack([matrix,a]);rhs=np.r_[rhs,b-a@initial]
        r=linprog(cost,A_ub=np.hstack([matrix,-matrix]),b_ub=rhs,bounds=bounds,method='highs-ds')
        assert r.success
        x=initial+r.x[:len(x)]-r.x[len(x):]
    data["multipliers"]=np.round(x,11).tolist()
    return data


if __name__=="__main__":
    data=repair(fit(16))
    (OUT/"candidate.json").write_text(json.dumps(data,indent=2))
