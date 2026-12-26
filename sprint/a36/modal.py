"""Scalar proof for graph-based polynomials with mode-dependent multipliers."""
from full import full,expand,setup,poly,A,ctx
from radial import shape,check
from table import out,unpack
from pathlib import Path
import csv,sys
if not __debug__: raise RuntimeError("Enable assertions")

def positive(p,a=A(-1),b=A(1),depth=0):
    q=p(poly([(a+b)/2,(b-a)/2])).coeffs()
    if q and q[0]>sum(abs(x) for x in q[1:]): return True
    if depth>20 or not q or q[0]<0: return False
    return positive(p,a,(a+b)/2,depth+1) and positive(p,(a+b)/2,b,depth+1)

def modes(n,k,s,ranges):
    ctx.prec=160+max(b+j for j,a,b in ranges)*8//5
    s=A(str(s))
    coeff,d,cost,mass=setup(n,k,s,ranges)
    data=[]
    p=full(n,k,coeff,data)
    return n,k,s,d,cost,data

def mass(n,p):
    c=A(1)
    total=A(0)
    for i in range(0,p.degree()+1,2):
        total+=p[i]*c
        c*=A(i+1)/(i+n)
    assert total>0
    return total

def proof(data,multipliers,profile=False):
    n,k,s,d,cost,parts=data
    p=poly([])
    assert len(parts)==len(multipliers)
    for (r,dim,w),co in zip(parts,multipliers):
        g=poly([A(a) for a in co])
        assert positive(g)
        p+=A(dim)*g*w*w
    F=expand(n,p*poly([-s,1]))
    assert all(x>0 for x in F)
    assert 0<s<1 and p(1)>0
    base=(1-s)*p(1)/F[0]*((1-s)/2)**(A(n)/2)
    M,T=32,A(12)
    Mass=mass(n,p)
    L=(p.degree()+1)//2
    terms=[]
    scale=A(1)
    for i in range(M+1):
        terms.append(p(s)/scale)
        p=p.derivative()
        scale*=i+1
    shifted=poly(terms)
    ctx.prec=160
    ell,H=shape(n,s,T,M,L,Mass,shifted)
    a,b=1,40000
    while b-a>1:
        m=(a+b)//2
        if check(n,s,T,A(m)/10000,ell,H)<0: a=m
        else: b=m
    D=A(a)/10000
    assert check(n,s,T,D,ell,H)<0
    t=T*n/(n-1)
    ratio=2*(-D*n/(2*(n-1))).exp()/(1-(1+t)*(-t).exp())**2
    if profile: print('ell,H,D,ratio',float(ell),float(H),float(D),float(ratio),flush=True)
    return base*ratio

def form(n,k,s,ranges,multipliers,upper):
    return [n,k,str(s),'|'.join(f'{j}:{a}:{b}' for j,a,b in ranges),
            '|'.join(' '.join(t) for t in multipliers),upper]

def verify(row):
    x=proof(modes(*unpack(row)),[c.split() for c in row['multipliers'].split('|')])
    assert 0<x<A(row['upper'])

if __name__=='__main__':
    with open(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('modal.csv')) as f:
        rows=list(csv.DictReader(f))
    seen=set()
    for i,row in enumerate(rows):
        verify(row)
        n=int(row['dimension'])
        assert n not in seen
        seen.add(n)
        if i%100==0: print('PASS',n,row['upper'],flush=True)
    print('PASS',len(seen),min(seen),max(seen))
