"""Independent check of the weighted partner bound. See star.md."""
from partner_cross import (Q,Fraction,fac,comb,P,A,x,need,gram,quad,basis,positive_ray,
    polynomials,univar,spherical,strips,long_value,box)
from pathlib import Path
import json,sys

def blend(values,u):
    work=list(values)
    while len(work)>1:work=[a+(b-a)*u for a,b in zip(work,work[1:])]
    return work[0]

def check(obj,extra=None):
    z,G=obj['z'],obj['G']
    T,t=Q(obj['T']),Q(obj['tau'])
    B,w,h,*cost=obj['b']
    chi=obj['chi']
    k=len(G[0])-1
    need(0<t<=T and T+t<=1 and k>0 and len(cost)>0)
    need(all(type(v)==int for v in z+obj['b']+chi) and min(w,B,h)>0 and min(chi)>=0 and chi[0]==max(chi)>0)
    def keep(y):return blend(chi,(y-2)/t)/chi[0]
    def budget(y):return blend(cost,(y-(2-t))/t)
    m=1
    while True:
        need(m*w<=B+h*m*(m-1)//2)
        if m*h>=w and m*h>=max(cost):break
        m+=1
    print("Multiplicity bound checked through",m)
    for i,g in enumerate(G):
        size=k+int(i==0)
        need(len(g)==size and all(len(row)==size and all(type(v)==int for v in row) for row in g))
        gram(g)
    print("Schur complements pass",len(G))
    p,f=polynomials(z)
    need(f[0]>0)
    print("Rays",positive_ray(f),positive_ray([-int(v) for v in P(p)(16*(2+t)+x).numer().coeffs()]))
    H=P(p)(16*x)*Q(2**17-2,fac(len(z)+6)//fac(7))
    v=basis(x,k,T)
    D=sum(quad(g,v,v) for g in G[1:])/2+(quad(G[0],[1]+v,[1]+v)-G[0][0][0])/2
    n=114
    E=P([Q(8**i,fac(i)) for i in range(n+1)])
    err=Q(20**(n+1),fac(n+1))/(1-Q(20,n+2))
    def test(poly,l,r):
        if l>=r:return
        s=l+(r-l)*x
        v=(P([])+poly)(s)
        print("Interval",l,r,univar(v*E(s)-H(s)-err*sum(abs(a) for a in v.coeffs())))
    test(B-D,1,1+T)
    test(B,1+T,2-t)
    for j in range(m+1):test(B+h*j*(j-1)//2-j*budget(x),2-t,2)
    test(w*keep(x),2,2+t)
    if extra:extra.intervals(test,B)
    K=spherical(G,k,T)
    ct=0
    regions=extra.polygons() if extra else ((*v,None) for v in strips(T,[(t,1)]))
    for r,s,b,l,u,short,charge in regions:
        a=2*(r+s)-b
        if short:
            d=sum(v*A**i for i,v in enumerate(long_value(H,l,u).coeffs()))
            if l<2+t:d-=keep(b)*budget(a)
        else:
            d=h*keep(a)*keep(b) if l<2+t else 0
        if charge:d-=charge(a)
        q=-K.compose(r,s,b)-d*(4*r*s)**(len(G)-1)
        n=box(q)
        ct+=n
        print("b interval",l,u,"short",short,"boxes",n)
    den=sum(v*(-1)**i for i,v in enumerate(z))
    total=Fraction(G[0][0][0],131070)+sum(z)+B
    val=Fraction(256,40320*den)*total
    need(0<val<Fraction(obj['claim']))
    print("Verified",ct,"boxes and lattice bound",val,"<",obj['claim'])

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("star.json")
    check(json.loads(path.read_text()))
