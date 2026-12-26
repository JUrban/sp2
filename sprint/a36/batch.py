"""One sum of squares per group of dimensions. Direct positive definiteness checks."""
from modal import positive, modes, mass, poly, expand, A, ctx, shape, check, out, unpack
from pathlib import Path
import csv,sys
if not __debug__: raise RuntimeError("Enable assertions")
HERE=Path(__file__).resolve().parent
HEAD=('dimension','k','s','rows','formula','upper')
from coefficients import formulas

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
    assert all(x>0 for x in coeff)
    assert p(1)>0
    return s,p,F

def values(n,k,s,ranges,formula,count):
    s,p,F=angular(n,k,s,ranges,formula)
    prec=ctx.prec
    M,T=36,A(14)
    L=(p.degree()+1)//2
    terms=[]
    scale=A(1)
    q=p
    for i in range(M+1):
        terms.append(q(s)/scale)
        q=q.derivative()
        scale*=i+1
    shifted=poly(terms)
    assert 1<=count<=n-5
    for dim in range(n,n-count,-1):
        ctx.prec=prec
        constant=mass(dim,F)
        moment=mass(dim,p)
        base=(1-s)*p(1)/constant*((1-s)/2)**(A(dim)/2)
        ctx.prec=155
        ell,H=shape(dim,s,T,M,L,moment,shifted)
        a,b=1,40000
        while b-a>1:
            m=(a+b)//2
            if check(dim,s,T,A(m)/10000,ell,H)<0: a=m
            else: b=m
        D=A(a)/10000
        assert check(dim,s,T,D,ell,H)<0
        t=T*dim/(dim-1)
        ratio=2*(-D*dim/(2*(dim-1))).exp()/(1-(1+t)*(-t).exp())**2
        yield dim,base*ratio

def form(n,k,s,ranges,formula,upper):
    return [n,k,str(s),'|'.join(f'{j}:{a}:{b}' for j,a,b in ranges),formula,' '.join(upper)]

def verify(path):
    seen=set()
    with Path(path).open() as f:
        for i,row in enumerate(csv.DictReader(f)):
            uppers=row['upper'].split()
            result=list(values(*unpack(row),row['formula'],len(uppers)))
            assert len(result)==len(uppers)
            for (dim,x),bound in zip(result,uppers):
                assert dim not in seen and 0<x<A(bound)
                seen.add(dim)
            if i%50==0: print('PASS',dim,bound,flush=True)
    print('PASS',len(seen),min(seen),max(seen))

if __name__=='__main__': verify(sys.argv[1] if len(sys.argv)>1 else HERE/'batches.csv')
