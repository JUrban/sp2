"""Finite shell comparisons, contour and gains for the Hermite packet proof."""
from flint import arb as A, ctx
from cert import alpha, tail1, tail2
ctx.prec=128

def entropy(u):
    return (1+u)*(1+u).log()-u*u.log()

def shell_rate(L,q,one_row):
    c=1-q/(2*L)
    if c<0:
        return A(0)
    if not c>0:
        assert c<A("1e-10")
        c=A("1e-10")
    assert c<A(".93")
    old=2*entropy((1/(1-c*c).sqrt()-1)/2)
    if not one_row or L<A(".54") or L>A("1.01"):
        return old
    g=A(".005")
    G=g*(1+g)
    y=c+A("2e-7")
    Q=(8*G+y*y+y*(16*G+y*y+64*G*G).sqrt())/(8*(1-y*y))
    a=((1+4*Q).sqrt()-1)/2
    assert a>A(".04") and a<A(".25")
    lo=(a-A("1e-15"))*(1+a-A("1e-15"))
    hi=a*(1+a)
    edge=2*(lo-G)/(hi*(2*a+1)**2).sqrt()
    assert edge*(1-A("5e-8"))>c+A("5e-8")
    new=2*(entropy(a)-entropy(g))+A("1e-9")
    return new if new<old else old

def covers(l,r,k,target,q,one_row,n=0):
    if k*l-shell_rate(r,q,one_row)>target+A(".0002"):
        return 1
    assert n<30,(l,r,k,target,q)
    z=(l+r)/2
    return covers(l,z,k,target,q,one_row,n+1)+covers(z,r,k,target,q,one_row,n+1)

pi=A.pi()
for D0,q0,Y0,one_row in [('3.75','.6366','3.8154',False),('3.70','.6366197','3.7663',True)]:
    D=A(D0); q=A(q0); Y=A(Y0)
    t=1/D
    h=(1+D**2).sqrt()/4
    ell=1/(4*h+D)
    C=(D-t)/4
    k=A(".14")
    hp=h+k*D/4
    beta=hp+((1+k)*t+ell)/4
    assert C>A(".857") and t<A(".271") and ell<A(".14")
    assert (hp/beta)**2*A(".6")>A(".49")
    assert (C*A(".49")).log()+tail1>A(".004")
    assert (C*A(".25")).log()+tail2>A(".004")
    longcost=alpha-((1+k)*hp/beta).log()
    assert (A(2)/A(".75")).log()-4*(beta-A(".75")) < -longcost-A(".0002")
    n=covers(A(".15"),A(".6"),C,A(0),q,False)
    p=covers(A(".49"),A(4),beta,longcost,q,one_row)
    assert n<100 and p<100000
    print("Packet ratio",D0,"short intervals",n,"long intervals",p)
    print("Long shell parameter",beta.str(16),"cost",longcost.str(16))
    x=(Y+(-pi*Y).exp()/2)/(1-2*Y*(-pi*Y).exp())
    assert x-1/(4*x)>D
    c=A(".318")
    b=pi*c/(2*(pi*Y).cosh()**2)
    assert 2/pi*(1-b)>q and A("2e-10")>b>A("2.11e-11")
    print("Slit height",Y0,"b",b.str(16))
    for m in [A("1e24"),A("5e26")]:
        tau=m*b**2
        eta=71*b.sqrt()+(17+tau.log()/2)/tau
        gain=(1-eta)*b/(2*A(2).log())
        print("Dimension",(2*m).str(6),"gain",gain.str(16))
        assert tau>446 and eta<A(".046")
