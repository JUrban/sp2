"""Audit the five-point constants by a uniform Arb grid and direct path norm bounds."""
from flint import arb, ctx
ctx.prec=100
A=arb
pi=A.pi()
s=A("1.25")
rho=A(".098")
f=1/(1+rho)
def check(z):
    h=(1+z*z).sqrt()/4
    t=1/z
    u=1/(z+4*h)
    C=(z-t)/4
    k=h+(t+u)/4
    assert C>A(".90778") and k<A("1.18")
    assert t<A(".258") and u<A(".127")
    assert abs((u-k)/(2*C))<A(".55")
    assert abs(1+(u-k)/(2*C))<A(".50")
    assert u/(2*C)<A(".07") and t/(2*C)<A(".15")
    B=k+(2*f-1)*C*C/k
    assert B>A("1.71")
    assert B*2*z/(1+z*z)>A(".75")
    assert C+s*(t*t+u*u)/4>A(".9334")
    assert s*A(".51")+((1-s*t)*(1-s*u)*A(".9334")).log()>A(".001")
    r=C/k
    assert (1+r)**2>2*(1+r-r*f)**2
    assert ((2*(1-r+r*f)**2-(1-r)**2)*h*h*A(".669")+(2*(1+r-r*f)**2-(1+r)**2)*A(".51")/4)>A(".3377")*B*B
    assert h*A(10).sqrt()+A("1.02").sqrt()/2<5
    assert A(".0007")*B*B>400*A("1e-6")
for i in range(50000):
    check(A(A("3.88832")+A(".34868")*(2*i+1)/100000,A(".34868")/100000))
print("parameter grid passed")
p=[A(".07"),A(".55"),A("1.15")]
v=[A("1.07"),A(".50"),A(".15")]
w=[A(".7"),A(1),A(".75")]
dot=lambda z:sum(i*j for i,j in zip(z,w))
bounds=[(A(".258")*x*dot(p)+A(".127")*y*dot(v)+(A(".59")/(1-rho) if j==1 else 0))/w[j]
        for j,(x,y) in enumerate(zip(p,v))]
print("row bounds",*[x.str(10) for x in bounds])
assert max(bounds)<1

def rate(L):
    if L<A(".31829"):return A(0)
    if L<A(".318311"):L=A(".31832")
    c=1-A(".31830985")/L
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
        if size<A(".0001"): size*=2
        n+=1
        l=r
    print("cells",n)
    assert n<10**6
grid(A(".15"),A(".669001"),A(".90778"),A(".00005"))
grid(A(".337"),A("4.00001"),A("1.7152700"),A("1.7026036").log()+A(".0000015"))
assert (A(2)/A(".75")).log()-4*(A("1.7152700")-A(".75")) < -A("1.7026036").log()-A(".0000015")

Y=A("3.951457")
t=(-pi*Y).exp()
x=(Y+t/2)/(1-2*Y*t)
assert x-1/(4*x)>A("3.88832")
b=pi*A(".318244")/(2*(pi*Y).cosh()**2)
m=A("1.05e28")
assert m*b*b*b.sqrt()>m.log()
assert (1-100*b.sqrt())*b/(2*A(2).log())>A("2.3784e-11")
print("conversion passed")
z=A("3.88832")
h=(1+z*z).sqrt()/4
C=(z-1/z)/4
k=2*h-C
B=k+(2*f-1)*C*C/k
assert B>A("1.7152700") and B/(h*h)<A("1.7026036")
assert 2/pi*(1-b)> A(".63661970")
assert 1/pi-A("1.025")*Y*Y*t>A(".318244")
print("tight parameters passed")
