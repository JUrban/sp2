"""Directed checks for a left edge at -1.1 b. Run threshold.py first."""
from math import factorial
from cert import A, b, H, pi, slope
if not __debug__:
    raise RuntimeError("Enable assertions")
T=pi/2
r=b.sqrt()
u=A('.014')
a=A('.1').sqrt()
k=A('4.9')
D=A('1.1')
d=D*b
L=230
def R(t):
    return u*t/(A('.1')+t)+k*t/(L*L+t)
assert k+u<A('5.1')
for j,cost in enumerate(('.066','4','7'),1):
    assert factorial(j)*(u/a**j+k/A(L)**j)<A(cost)
assert A('.816')*r<A('.002')
assert 2-pi*pi/3+657*A('1.01')*b<0

# Tilt at imaginary arguments.
assert (pi/4).sinh()<1 and H>409
q=(A('.003')/A('.4'))**2
assert slope/2>A('.55')
assert 2*(3-q)/(A('.4')**3*(1-q)**2*A('.55'))<1000
assert (pi/4).cosh()<2 and A('2000')/H**2<A(1)/3
assert 96*D**3*b/6<A('.001')
assert A('.25')**2/b>19000 and R(19000)>A('1.2')
assert D**2/2+15000*D**3*b/6<A('.616')
assert R(30)>A('.0166') and A('.01')**2/b>30
assert A('.616')-D+A('.001')*b-A('.0166')<-A('.5004')
assert D**2/2+310*D**3*b/6<A('.606')
assert R(A('.11'))>A('.007')
print("PASS derivatives and heights off the short interval")

# Taylor bounds up to t = 0.11.
z=A('.0006')
assert d*d+A('.11')*b<z*z
assert pi*pi/3+657*z<A('3.7')
assert T-38*z>A('1.54') and T+38*z<A('1.60')
assert T-2*z>A('1.56') and T+2*z<A('1.58')
assert 2*T**3/3+18*z<A('2.61')
J=A('3.7')-(2*T**3-2813*z)/A('1.58')+3*A('1.60')*A('2.61')/A('1.56')**2-2*(A('1.54')/A('1.58'))**3
assert J<A('3.16') and A('3.16')*D**3/6<A('.702')
V=A('.1032')
assert V*D+V**3/2<A('.115')
assert A('.1')-A('.84')*A('.11')>d
assert A('.84')*V<A('.087')
assert A('.087')/10+(A('.087')-A('.03528'))**2/(4*A('.3528'))<u
assert A('.702')+A('.001')+A('.115')<A('.84')
print("PASS short interval, upper bound on third derivative",J.str(12))

m=5*10**15
tau0=m*b*b
v0=A('.08')*r
assert 1-(T*A('.01'))**2/6>A('.9999') and A('.9999')*T/3>A('.5235')
assert A('.55')*v0*v0/b+A('1.002')/(T-6*v0)<A('.642')
assert 2*A('1.571')*A('.642')**A('1.5')/(3*A('.5235').sqrt())<A('.745')
gap=(A('.005')-A('1.44')*r)*b*r
assert m*gap>2 and (10*m*m/(A('.001')*b)).log()<m*gap
assert tau0>52900 and 1/(2*tau0.sqrt())<A('.003')
assert A('4.62')*(A('5.02')/tau0.sqrt()+A('2.65')*(A('1.15')+A('1.01')))<28
print("PASS new right energy cost and reconstruction")
for n,bound in ((10**16,'.60440288415'),(2*10**16,'.60440288602'),
                (5*10**16,'.60440288719'),(10**17,'.60440288760'),
                (10**18,'.604402888'),(2*10**20,'.604402888049')):
    tau=n*b*b/2
    loss=A('.816')*r+10*(A('.84')*b+(A('3.35')+tau.log()/2)/tau)
    assert 2*b<loss<A('.0032')
    assert loss/10+loss**2/2<A('.0004')
    exponent=((2*pi).log()-1+b*(1-loss))/(2*A(2).log())
    assert exponent>A(bound)
    print("PASS",n,"eta",loss.str(14),"exponent",exponent.str(20))

