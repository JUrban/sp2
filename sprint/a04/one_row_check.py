"""Independent scalar replay of the one-row packet parameters."""
from flint import arb,ctx
ctx.prec=128
A=arb
pi=A.pi()
rho=A(".364")
f=1/(1+rho)
D0=A("3.87737")
D1=A("3.891")
beta=A("1.445196")
ratio=A("1.4421321")
def matrix(z):
    h=(1+z*z).sqrt()/4
    t=1/z
    u=1/(z+4*h)
    C=(z-t)/4
    k=h+(t+u)/4
    assert C>A(".90486")
    B=k+(2*f-1)*C*C/k
    assert B>A("1.44") and B*2*z/(1+z*z)>A(".6")
    s=A("1.25")
    assert C+s*(t*t+u*u)/4>A(".9306")
    assert s*A(".51")+((1-s*t)*(1-s*u)*A(".9306")).log()>A(".001")
    r=C/k
    assert (1+r)**2>2*(1+r-r*f)**2
    assert ((2*(1-r+r*f)**2-(1-r)**2)*h*h*A(".65")+(2*(1+r-r*f)**2-(1+r)**2)*A(".51")/4)>A(".3377")*B*B
    assert h*A(10).sqrt()+A("1.02").sqrt()/2<5
    assert A(".0007")*B*B>400*A("1e-6")
    x=[t/(2*k)-1,t/(2*k)-A(".5"),t/(2*k)]
    y=[-t+t*(t+u)/(4*k)+2*f*C*v for v in x]
    w=[A(".08"),A(1),A(".185")]
    for i in range(3):
        v=[t-t*t/(4*k)+2*f*k*x[i]*x[j]+(k/(2*(1-rho)) if i==j==1 else 0)-y[i]*y[j]/B for j in range(3)]
        assert sum(abs(e)*p for e,p in zip(v,w)) < w[i]
    return B,h
for j in range(2048):
    matrix(A(D0+(D1-D0)*(2*j+1)/4096,(D1-D0)/4096))
B,h=matrix(D0)
assert B>beta and B/(h*h)<ratio
print("path matrix and parameter grid passed")
def entropy(v):return (1+v)*(1+v).log()-v*v.log()
def rate(L):
    if L<A(".3183"):return A(0)
    if L<A(".31831"):L=A(".31832")
    c=1-A(".31830985")/L
    B=2*entropy(((1-c*c).rsqrt()-1)/2)
    if L>A(".54") and L<A("1.01"):
        b=A(".005")
        G=b*(1+b)
        y=c+A("2e-7")
        d=4*(1-y*y)
        e=8*G+y*y
        Q=(e+(e*e-16*d*G*G).sqrt())/(2*d)
        a=((1+4*Q).sqrt()-1)/2
        assert A(".04")<a<A(".25")
        a0=a-A("1e-15")
        assert 2*(a0*(1+a0)-G)*(pi/10001).cos() > (c+A("5e-8"))*(1+2*a)*Q.sqrt()
        return B.min(2*(entropy(a)-entropy(b))+A("1e-9"))
    return B
def cover(l,h,b,margin,depth=0):
    if b*l-rate(h)>margin:return 1
    assert depth<35,(l,h)
    u=l+(h-l)*A(".46")
    return cover(l,u,b,margin,depth+1)+cover(u,h,b,margin,depth+1)
print("shells",cover(A(".15"),A(".65"),A(".90486"),A(".00005")),
      cover(A(".337"),A(4),beta,ratio.log()+A(".0000015")))
assert (A(2)/A(".75")).log()-4*(beta-A(".75")) < -ratio.log()-A(".0000015")
Y=A("3.940677")
t=(-pi*Y).exp()
x=(Y+t/2)/(1-2*Y*t)
assert x-1/(4*x)>D0
b=pi*A(".318243")/(2*(pi*Y).cosh()**2)
assert 2/pi*(1-b)> A(".63661970")
assert 1/pi-A("1.025")*Y*Y*t>A(".318243")
assert b.sqrt()<A("6e-6") and A(20462)*b<b.sqrt()
for m,g in [(A("1e24"), A("2.5034e-11")),(A("5e26"), A("2.5453e-11"))]:
    tau=m*b*b
    eta=71*b.sqrt()+(17+tau.log()/2)/tau
    assert tau>1246 and eta<A(".017") and m*b*b.sqrt()>A("2e8")
    gain=(1-eta)*b/(2*A(2).log())
    print("gain",gain.str(14))
    assert gain>g
