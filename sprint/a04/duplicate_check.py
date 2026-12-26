"""Audit the five-point constants by a uniform Arb grid and direct path norm bounds."""
from flint import arb, ctx
ctx.prec=100
A=arb
pi=A.pi()
s=A("1.25")
def check(z):
    h=(1+z*z).sqrt()/4
    t=1/z
    u=1/(z+4*h)
    C=(z-t)/4
    k=h+(t+u)/4
    assert C>A(".90849") and k<A("1.18")
    assert t<A(".258") and u<A(".127")
    assert abs((u-k)/(2*C))<A(".55")
    assert abs(1+(u-k)/(2*C))<A(".50")
    assert u/(2*C)<A(".07") and t/(2*C)<A(".15")
    B=k+C*C/k
    assert B>A("1.8504") and B/(h*h)<A("1.83438")
    assert C+s*(t*t+u*u)/4>A(".934")
    assert s*A(".51")+((1-s*t)*(1-s*u)*A(".934")).log()>A(".001")
    r=C/k
    assert (1+r)**2>2
    assert ((2-(1-r)**2)*h*h*A(".67")+(2-(1+r)**2)*A(".51")/4)>A(".3377")*B*B
    assert h*A(10).sqrt()+A("1.02").sqrt()/2<5
    assert A(".0007")*B*B>400*A("1e-6")
for i in range(50000):
    check(A(A("3.891")+A(".346")*(2*i+1)/100000,A(".346")/100000))
print("parameter grid passed")
p=[A(".07"),A(".55"),A("1.15")]
v=[A("1.07"),A(".50"),A(".15")]
bounds=[A(".258")*x*sum(p)+A(".127")*y*sum(v)+(A(".59") if j==1 else 0)
        for j,(x,y) in enumerate(zip(p,v))]
print("row bounds",*[x.str(10) for x in bounds])
assert max(bounds)<1

def rate(L):
    if L<A(".31829"):return A(0)
    if L<A(".31831"):L=A(".31832")
    c=1-A(".3183")/L
    u=(1/(1-c*c).sqrt()-1)/2
    return 2*((1+u)*(1+u).log()-u*u.log())

def grid(l,h,b,margin):
    n=0
    size=A(1)/10000
    while l<h:
        r=l+size
        if not (b*l-rate(r)>margin):
            size/=2
            assert size>A("1e-7")
            continue
        n+=1
        l=r
    print("cells",n)
    assert n<10**6
grid(A(".15"),A(".67001"),A(".90849"),A(".00005"))
grid(A(".337"),A("4.00001"),A("1.8504"),A("1.83438").log()+A(".00022"))
assert (A(2)/A(".75")).log()-4*(A("1.8504")-A(".75")) < -A("1.83438").log()-A(".00022")

Y=A("3.9541")
t=(-pi*Y).exp()
x=(Y+t/2)/(1-2*Y*t)
assert x-1/(4*x)>A("3.891")
b=pi*A(".318")/(2*(pi*Y).cosh()**2)
m=A("1.08e28")
assert m*b*b*b.sqrt()>m.log()
assert (1-100*b.sqrt())*b/(2*A(2).log())>A("2.3374e-11")
print("conversion passed")
