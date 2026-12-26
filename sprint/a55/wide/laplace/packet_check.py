"""Directed radial Laplace bounds at m >= 2*10^9."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/"a37/improve"))
from pos import A,prepare,check_real,angular,real
import data,packet
m=A(2*10**9)
pi=A.pi()
P=prepare([tuple(map(A,row)) for row in data.factors])
d=A("1.999999")
N=d*m
assert A("2.501e-10")*N>1
P=[(a,b,b2,c,c+A("1.251e-10","1.251e-10")) for a,b,b2,c,v in P]
packet.P[:]=P

def curvature(l=A(0),h=A(1),depth=0):
    x=A((l+h)/2,(h-l)/2)
    beta=A(1)
    V=A(2)
    for a,b,b2,c,v in P:
        z=x-a*(1-x)
        y=b2*(1-x)**2
        q=z*z+y
        if not q>0: break
        t=x*x/q
        p=t.upper().sqrt()
        if not p<152:break
        beta-=2*v*t*(z*z-y)/q
        V+=4*v*(p/(1-p*A(".00112")))**3
    else:
        if A(".04")<beta<500 and V<1100*beta and V<1100*beta*beta.sqrt():
            return 1
    assert depth<27,(l,h,beta,V)
    u=(l+h)/2
    return curvature(l,u,depth+1)+curvature(u,h,depth+1)

def check():
    assert all(0<a<3 and 0<b and a<151*b and 0<c for a,b,b2,c,v in P)
    slack=A(".99")-2*sum(v for a,b,b2,c,v in P)
    assert slack>0 and 430**2<N
    assert check_real(P,A(".333",".001"))[2]>A(".5")
    assert sum(abs(1-2*a)/((A(".5")-a)**2+b2) for a,b,b2,c,v in P)<430
    assert 70/N.sqrt()<A(".00112")
    assert 1100*70/(6*N.sqrt())<A(".21")
    assert 1100*8**3/(6*N.sqrt())<pi/2
    assert (-A(".5")-1100/(6*N.sqrt())).exp()*(1100/(6*N.sqrt())).cos()>A(".6")
    assert (-A(".29")*64).exp()/(8*A(".29"))<A(".001")
    assert A(500).sqrt()*(-A(".0025")*70**2).exp()/(A(".0025")*70)<A(".001")
    assert 2*(500*N).sqrt()*(-A(".005")*N*A(2).log()).exp()/(A(".005")*N-1)<A(".001")
    assert (A("1.2")-A(".003"))/(2*pi*A(500).sqrt())>A(".008")
    assert A(".008")*(2*pi).sqrt()*A(-2).exp()>A(".001")
    alpha=d-1
    assert (1/(6*m*(1-alpha))).exp()/(1-alpha**2).sqrt()<1000
    print("Real cells",real(P),"curvature cells",curvature(),flush=True)
    print("Angular cells",angular(P,slack),flush=True)
    packet.short_and_tail()
    for beta,B,l,r in packet.lines:
        assert beta>0 and B>-A(6).log()
        print("Vertical",beta.str(10),packet.cover(packet.terms(beta),B+A("1e-6")),flush=True)

if __name__=="__main__":
    check()
