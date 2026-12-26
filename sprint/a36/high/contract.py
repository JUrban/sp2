"""Rigorous angular contraction through positive-degree Gegenbauer generators."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from batch import positive, modes, mass, poly, expand, A, ctx, shape, check, out, unpack, formulas
import mix
formulas.update(first=mix.regularize(mix.first,.04))
formulas.update(second=mix.regularize(mix.second,.04))
formulas.update(third=mix.regularize(mix.third,.04))
from time import process_time
if not __debug__: raise RuntimeError("Enable assertions")

def angular(n,k,s,ranges,formula):
    n,k,s,d,cost,parts=modes(n,k,s,ranges)
    assert 0<s<1 and k>0
    p=poly([])
    x2=poly([1,0,-1])
    for r,dim,w in parts:
        z=A(r*(r+n-4))/(k*(k+n-4))
        g=poly([])
        for row in reversed(formulas[formula]):
            a=poly([])
            for j in range(len(row)-2,-1,-2):
                a=a*x2+poly([A(str(c)) for c in row[j:j+2]])
            g=g*z+a
        assert positive(g)
        p+=(w*w)*(g*A(dim))
    F=p*poly([-s,1])
    coeff=expand(n,F)
    return s,p,F,coeff

def lower(n,v):
    c=A(1)/(n-2)
    S=[A(0),A(0)]
    w=v.copy()
    for j in reversed(range(len(v))):
        S[j%2]+=v[j]*(2*j+n-2)
        w[j]=S[j%2]*c
    return w

def euler(n,v):
    S=[A(0),A(0)]
    w=v.copy()
    for j in reversed(range(len(v))):
        w[j]=v[j]*j+S[j%2]
        S[j%2]+=v[j]*(2*j+n-2)
    return w

def contract(n,v,h,bits):
    assert h>0 and all(x>0 for x in v)
    v1=euler(n,v)
    K=max((x/y).upper() for x,y in zip(v1,v))*h
    assert 0<K<20
    # exponential Taylor with componentwise majorant
    t=K
    m=1
    tol=A(2)**(-bits)
    while True:
        t=t*K/(m+1)
        if 2*K<m+2 and 2*t<tol: break
        m+=1
        assert m<1000
    w=v
    for j in range(m,0,-1):
        a=h/j
        w=[x-a*y for x,y in zip(v,euler(n,w))]
    eps=A(0,tol)
    z=[x+y*eps for x,y in zip(w,v)]
    return z,m,float(K)

def jet(p,s,M):
    terms=[]
    scale=A(1)
    for i in range(M+1):
        terms.append(p(s)/scale)
        p=p.derivative()
        scale*=i+1
    return terms

def bounds(n,p,s,lam,terms,count):
    prec=ctx.prec
    T=A(14)
    q=p(poly([0,lam]))
    F=q*poly([-s/lam,1])
    L=(q.degree()+1)//2
    assert q(1)>0
    end=F(1)
    for dim in range(n,n-count,-1):
        ctx.prec=prec
        constant=mass(dim,F)
        moment=mass(dim,q)
        base=end/constant*((1-s/lam)/2)**(A(dim)/2)
        ctx.prec=150
        shifted=poly([t*lam**i for i,t in enumerate(terms)])
        ell,H=shape(dim,s/lam,T,len(terms)-1,L,moment,shifted)
        a,b=1,40000
        while b-a>1:
            m=(a+b)//2
            if check(dim,s/lam,T,A(m)/10000,ell,H)<0: a=m
            else: b=m
        D=A(a)/10000
        assert check(dim,s/lam,T,D,ell,H)<0
        t=T*dim/(dim-1)
        ratio=2*(-D*dim/(2*(dim-1))).exp()/(1-(1+t)*(-t).exp())**2
        yield dim,base*ratio
    ctx.prec=prec

def values(n,k,s,ranges,formula,slope,count,stride,debug=False):
    start=process_time()
    s,p,F,v=angular(n,k,s,ranges,formula)
    prec=ctx.prec
    terms=jet(p,s,36)
    assert 0<count<n-6 and 2<=stride<=8 and stride%2==0
    if debug: print('start',n,process_time()-start,min(c.rel_accuracy_bits() for c in v),flush=True)
    for d in range(0,count,stride):
        ctx.prec=196
        if d:
            for j in range(d-stride,d,2): v=lower(n-j,v)
            h=A(slope)*stride/n
            v,m,K=contract(n-d,v,h,132)
            if debug:
                bad=[j for j,x in enumerate(v) if not x>0]
                print('scale',d,round(process_time()-start,2),m,round(K,2),min(c.rel_accuracy_bits() for c in v),len(bad),bad[:3],flush=True)
        assert all(x>0 for x in v)
        ctx.prec=prec
        lam=(-A(slope)*d/n).exp()
        yield from bounds(n-d,p,s,lam,terms,min(stride,count-d))
