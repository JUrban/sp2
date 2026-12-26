"""Directed interval checks for the five-point estimate."""
from flint import arb, ctx
ctx.prec=128
a=arb
pi=a.pi()
D0=a("3.87737")
D1=a("3.891")
C0=a(".90486")
beta0=a("1.445196")
ratio=a("1.4421321")
s=a("1.25")
def classical(L):
    c=1-a(".31830985")/L
    if c < 0:
        return a(0)
    if not c>0:
        assert c < a(".00001")
        c=a(".00001")
    u=(1/(1-c*c).sqrt()-1)/2
    return 2*((1+u)*(1+u).log()-u*u.log())
def entropy(u):
    return (1+u)*(1+u).log()-u*u.log()
def rate(L):
    old=classical(L)
    if L<a(".54") or L>a("1.01"):
        return old
    s=1-a(".31830985")/L
    b=a(".005")
    B=b*(1+b)
    y=s+a("2e-7")
    Q=(8*B+y*y+y*(16*B+y*y+64*B*B).sqrt())/(8*(1-y*y))
    u=((1+4*Q).sqrt()-1)/2
    assert u>a(".04") and u<a(".25")
    eps=a("1e-15")
    lower=(u-eps)*(1+u-eps)
    upper=u*(1+u)
    edge=2*(lower-B)/(upper*(2*u+1)**2).sqrt()
    assert edge*(1-a("5e-8"))>s+a("5e-8")
    ans=2*(entropy(u)-entropy(b))+a("1e-9")
    return ans if ans<old else old
def shells(l,r,k,c,n=0):
    if k*l-rate(r)>c:
        return 1
    assert n<30,(l,r,k,c,n)
    mid=(l+r)/2
    return shells(l,mid,k,c,n+1)+shells(mid,r,k,c,n+1)
print("Short shells",shells(a(".15"),a(".65"),C0,a(".00005")))
print("Long shells",shells(a(".337"),a(4),beta0,ratio.log()+a(".0000015")))
assert (a(2)/a(".75")).log()-4*(beta0-a(".75")) < -ratio.log()-a(".0000015")
assert D1 > D0

# Small matrices, zero-based order i, j, k, l, l'.
def minor(m, omit):
    return [[x for j,x in enumerate(row) if j not in omit] for i,row in enumerate(m) if i not in omit]
def eliminate(m, i):
    return [[m[r][s]-m[r][i]*m[i][s]/m[i][i] for s in range(len(m))] for r in range(len(m))]
def path(m, perm):
    n=len(perm)
    v=[[sum(m[i][j] for i in perm[:r+1] for j in perm[:s+1]) for s in range(n-1)] for r in range(n-1)]
    # Sylvester criterion by leading Gaussian pivots of I-v.
    z=[[(i==j)-x for j,x in enumerate(row)] for i,row in enumerate(v)]
    for i in range(n-1):
        assert z[i][i]>0, (m,perm,z)
        z=eliminate(z,i)

def verify(D):
    t=1/D
    h=(1+D**2).sqrt()/4
    ell=1/(D+4*h)
    C=h-(t+ell)/4
    k=h+(t+ell)/4
    r=C/k
    rho=a(".364")
    f=1/(1+rho)
    beta=k+(2*f-1)*C*r
    assert C>C0 and beta>beta0 and beta/h**2<ratio
    assert C-a(".2")>a(".7")
    tc=t-s*t*t
    lc=ell-s*ell*ell
    assert tc>0 and lc>0
    assert s*a(".51")+((1-s*t)*(1-s*ell)*a(".9306")).log() > a(".001")
    assert C+s*(t*t+ell*ell)/4 > a(".9306")
    estimate=((2*(1-r+r*f)**2-(1-r)**2)*h*h*a(".65")+(2*(1+r-r*f)**2-(1+r)**2)*a(".51")/4)/beta**2
    assert 2*(1+r-r*f)**2-(1+r)**2<0 and estimate>a(".3377"),(D,estimate)
    assert h*a(10).sqrt()+a("1.02").sqrt()/2 < 5
    assert r<1 and beta>a("1.44")
    T=t/2+C
    L=ell/2+C
    Q=[[k,-T,-L,C,0],[-T,k,C,-L,0],[-L,C,k,-T,0],[C,-L,-T,k,0],[0]*5]
    M=eliminate(Q,3)
    path(M,[1,0,2])
    z=Q[3][:3]+[0,k]
    x=Q[3]
    B=[[M[i][j]+(x[i]*x[j]+z[i]*z[j]-rho*(x[i]*z[j]+z[i]*x[j]))/(k*(1-rho*rho)) for j in range(5)] for i in range(5)]
    N=eliminate(B,0)
    path(N,[1,3,4,2])

def grid(l,r,n=0):
    z=a((l+r)/2,(r-l)/2)
    try:
        verify(z)
        return 1
    except AssertionError:
        if n>22: raise
    midpoint=(l+r)/2
    return grid(l,midpoint,n+1)+grid(midpoint,r,n+1)
print("D intervals",grid(D0,D1))
Y=a("3.940677")
t=(-pi*Y).exp()
x=(Y+t/2)/(1-2*Y*t)
print("D",x-1/(4*x))
assert x-1/(4*x)>D0
b=pi*a(".318243")/(2*(pi*Y).cosh()**2)
gain=a(".99")*b/(2*a(2).log())
print("b",b.str(16),"gain",gain.str(16))
print("OK")
m=a("1.05e28")
assert m*b*b*b.sqrt()>m.log()
eta=100*b.sqrt()
bit_gain=(1-eta)*b/(2*a(2).log())
print("Finite n>=2.1e28 gain",bit_gain.str(16))
assert bit_gain>a("2.3784e-11")
assert 2/pi*(1-b)>a(".63661970")
assert 1/pi-a("1.025")*Y**2*t>a(".318243")
assert (a(20000).log()/a("1e24"))+a("1e-7")<a(".0000005")
print("Sharp parameter checks passed")
for m in [a("1e24"),a("5e26")]:
    tau=m*b**2
    eta=71*b.sqrt()+(17+tau.log()/2)/tau
    gain=(1-eta)*b/(2*a(2).log())
    print("Dimension",2*m,"tau",tau.str(16),"eta",eta.str(16),"gain",gain.str(16))
    assert tau>a(1246) and eta<a(".017")
    assert gain>a("2.5034e-11")
    if m>a("1e26"): assert gain>a("2.5453e-11")
assert b.sqrt()<a(".000006")
assert a("1e24")*b*b.sqrt()>a("2e8")
assert a("20462")*b<b.sqrt()
