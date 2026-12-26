"""Second implementation of the common-neighbor replay.

Independent Gram, harmonic, triangle, one-variable, Laguerre and physical
checks. Uses a28 for the spherical part and the original compact profile
checker for the line and ray tests. No search module is imported.
"""
from pathlib import Path
import sys
import json
from math import comb, factorial
from fractions import Fraction
from flint import fmpq as Q, fmpq_poly, fmpz_poly, arb, ctx
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'sprint/a28/bv3'))
sys.path.insert(0,str(ROOT/'external/alexlegeartis_SpherePackings/research'))
import independent as sphere
from compact_profiles_20261212 import verify as line

X=fmpq_poly([0,1])
def bound(x,h,dim=16):
    r2=1+h/2-x/4
    if dim==15:
        assert x>h**2
        r2=x*r2/(x-h**2)
    if 4*r2<1: return 1
    assert r2<1
    t=(2*r2-1)/(2*r2)
    a=X-t
    candidates=[a,a*(X+1)]
    if t>0: candidates.append(a*(dim*t*X+1)**2)
    counts=[]
    for p in candidates:
        rem=p
        while rem.degree()>=1:
            basis=sphere.gegen(dim,rem.degree(),X)
            d=rem.leading_coefficient()/basis.leading_coefficient()
            if d<0:break
            rem-=d*basis
        if rem.degree()==0 and rem[0]>0:
            counts.append(int((p(1)/rem[0]).floor()))
    return min(counts)

def check_poly(p,a,b):
    # Descartes after x=(a+b*t)/(1+t).
    assert a<b
    u=p(a+(b-a)*X)
    assert u(0)>0 and u(1)>0
    d=u.degree()
    poly=fmpz_poly(u.numer().coeffs()[::-1])
    stack=[(poly(fmpz_poly([1,1])),0)]
    while stack:
        g,it=stack.pop()
        assert it<75 and g[0]>0 and g.leading_coefficient()>0
        if min(g.coeffs())>=0:continue
        L=fmpz_poly([1,2])
        stack.extend([(g(L),it+1),(fmpz_poly(g.coeffs()[::-1])(L),it+1)])

def angles(base,w,h,edges,B):
    layers=[]
    cache={}
    guard=Q(w.get('guard',w['h']))
    if 'parts' in w:
        assert w.get('projected') and h<=guard and guard<1
        tables=[[Q(q) for q in r] for r in w['fees']]
        points=list(map(Q,w['parts']))
        assert points[0]==0 and points[-1]==h and len(tables)+1==len(points)
        assert all(j<i for i,j in zip(points[1:],points))
        assert all(len(rr)+1==len(edges) and min(rr)>=0 for rr in tables)
    else:
        assert guard==h
    subtract={}
    projected=w.get('projected',False)
    assert type(projected) is bool
    angular_sum={}
    contributions=[]
    constant=Q(0)
    total=Q(0)
    for record in w['caps']:
        info=record if 'cap' in record else base['weighted'][record['source']]
        cap=info['cap']
        k=info['power']
        u=Q(info['self_shift'])
        assert type(k) is int and k>=1 and 0<=u<=1
        key=json.dumps([cap,k,str(u),record['scale'],record['a'],record.get('vector')],sort_keys=True)
        if key not in cache:
            c,bare,p,diagonal,cross=sphere.gram(16,cap)
            T=Q(1,2)/(1-c)
            assert 1<T<min(edges[0],Q(2))
            z=Q(record['scale'])
            a=list(map(Q,record['a']))
            assert z>0 and min(a)>=0
            p=1+z*p+sum(m*sphere.gegen(16,j,X)/comb(13+j,j) for j,m in enumerate(a,1))
            f=z*(diagonal+u*cross)
            N=1+sum(a)+z*bare
            A=N-z*(sphere.entry(cap['b']['b00'])+(1-u)**2*diagonal(1))
            J=Q(0)
            if 'vector' in record:
                v=list(map(Q,record['vector']))
                m=cap['d_bv']+1
                assert len(v)==m
                mat=cap['G'][0]['entries']
                G=[sphere.gegen(16,i,X) for i in range(m)]
                q=sum(v[i]*sphere.entry(mat[i][j])*G[j]*z for i in range(m) for j in range(m))
                J=sum(v[i]*sphere.entry(mat[i][j])*v[j]*z for i in range(m) for j in range(m))
                assert J>=0
                A=1+sum(a)+2*q(1)-J
                f=z*diagonal+2*q
            assert N>=A>0
            sphere.weighted_triangle(p,k,T,f)
            sphere.strictly_positive(f,Q(-1),c)
            pts=[1-x/2 for x in edges]
            sphere.strictly_positive((1-(1+guard)**(-k))*f-2*p,pts[-1],pts[0])
            check_poly(-p,pts[0],Q(1,2))
            check_poly(-p,Q(-1),pts[-1])
            if not projected:
                for cost,lo,hi in zip(B,pts[1:],pts[:-1],strict=True):
                    check_poly(cost-p,lo,hi)
            cache[key]=a,p,f,c,T,N,A,J
            print("Angles PASS",float(c),float(N),float(A),flush=True)
        a,p,f,c,T,N,A,J=cache[key]
        price,m=Q(record['alpha']),Q(record['M'])
        assert price>=0
        contributions.append((T,k,price*(2*m-N),price*A,price*J))
        if projected:
            assert 1+guard<T
            subtract[k]=subtract.get(k,0)+price*f
            angular_sum[k]=angular_sum.get(k,0)+price*p
        constant+=price*m**2
        total+=price
        if 'layer' in record:
            import cross_layer
            end,eta,G=cross_layer.check(record['layer'],a,p,f,k,T)
            assert end<edges[0]
            layers.append((T,end,price*(2*m*eta-G)))
    if projected:
        floor=min(angular_sum)
        d=max(angular_sum)-floor
        if 'parts' in w:
            assert total>0
            test_bands(angular_sum,subtract,total,edges,points,guard,tables)
            return contributions,constant,total,layers
        t=1/(1+h)
        assert total>0
        for i in range(d+1):
            # Powers of t+(1-t)x converted to Bernstein degree d.
            def basis(j):
                return sum(comb(j,r)*Q(comb(i,r),comb(d,r))*t**(j-r)*(1-t)**r
                           for r in range(min(i,j)+1))
            p=sum(basis(k-floor)*v for k,v in angular_sum.items())
            for cost,lo,hi in zip(B,pts[1:],pts[:-1],strict=True):
                check_poly(total*cost-p,lo,hi)
        print('Angular sum PASS',d+1,flush=True)
    return contributions,constant,total,layers

def test_bands(P,F,total,e,levels,guard,fees):
    k0=min(P)
    n=max(P)-k0
    def terms(a,b):
        hi=1/(1+a)
        lo=1/(1+b)
        for i in range(n+1):
            q=0
            for k in P:
                j=k-k0
                factor=sum(comb(j,r)*Q(comb(i,r),comb(n,r))*lo**(j-r)*(hi-lo)**r
                           for r in range(min(i,j)+1))
                q+=factor*(P[k]+(hi**k-1)*F[k]/2)
            yield hi**k0*q
    if guard>levels[-1]:
        for q in terms(levels[-1],guard):
            check_poly(-q,1-e[-1]/2,1-e[0]/2)
    for a,b,limits in zip(levels,levels[1:],fees):
        for q in terms(a,b):
            for x,y,z in zip(e,e[1:],limits):
                check_poly(z*total-q,1-y/2,1-x/2)
    print("Rational excess bands PASS",len(fees),flush=True)

def verify(w):
    base={} if all('cap' in q for q in w['caps']) else json.loads((HERE.parent/'d16/refined.json').read_text())
    e=list(map(Q,w['edges']))
    b=list(map(Q,w['fees'][0] if 'parts' in w else w['fees']))
    h=Q(w['h'])
    assert h>0 and min(b)>=0 and len(b)+1==len(e)
    assert all(x<y for x,y in zip(e,e[1:])) and e[-1]<4
    contrib,cost,mult,layers=angles(base,w,h,e,b)
    ctx.prec=768
    s=Q(w['s0'])
    assert s>0
    P,H=line.polynomials(16,list(map(Q,w['laguerre'])))
    assert P(0)>0 and H(0)>0
    cuts=sorted({Q(1)}|{t for t,*_ in contrib}|{b for _,b,_ in layers})
    line.ray(H,Q(0))
    line.ray(-P,s*cuts[-1])
    cnt=0
    for a,d in zip(cuts,cuts[1:]):
        def allowance(v):
            value=derivative=arb(0)
            for t,k,f,g,j in contrib:
                if d<=t:
                    q=v**(-k)
                    value+=q*(f+(g+j*q)*(1-q))
                    derivative-=k*q*(f+g*(1-2*q)+j*q*(2-3*q))/v
            value+=sum(amt for left,right,amt in layers if left<=a and d<=right)
            return value,derivative
        cnt+=line.pair(P,s,Q(1),allowance,a,d)
    print("Rays and short segments PASS",cnt,flush=True)
    cnt=0
    if 'parts' in w:
        points=list(map(Q,w['parts']))
        for low,high,table in zip(points,points[1:],w['fees']):
            for x,y,val in zip(e,e[1:],table):
                if not Q(val):continue
                a=x*(8+4*low-low*low)/8
                stop=y*(1+high/2)
                if y<2:stop+=(2-y)*high**2/8
                assert stop>a>=x
                price=arb(-mult*Q(val)*bound(a,h,15))
                cnt+=line.pair(P,s,Q(1),lambda v:(price,arb(0)),a,stop)
    for a,d,fee in ([] if 'parts' in w else zip(e[:-1],e[1:],b,strict=True)):
        if not fee:continue
        if w.get('projected',False):
            price=arb(-mult*fee*bound(a,h,15))
            stop=max(d+h,d*(1+h/2))
        else:
            price=arb(-mult*fee*bound(a,h))
            stop=d+2*h
        cnt+=line.pair(P,s,Q(1),lambda v:(price,arb(0)),a,stop)
    print("Long segments PASS",cnt,flush=True)
    rho=(P(0)+cost)/H(0)*(s/8)**8/factorial(8)
    digits=Fraction(w['upper'])
    exact=Fraction(str(rho))
    assert 0<digits-Fraction(1,10**15)<=exact<digits
    print("Independent 16D PASS <",format(float(digits),'.15f'),flush=True)

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'mid.json'
    verify(json.loads(path.read_text()))
