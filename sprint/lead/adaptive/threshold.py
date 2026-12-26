"""Directed scalar checks for the earlier onset of the polynomial contour."""
from math import factorial
from cert import A, b, H, pi, d1, d3, d5, d7, parts, slope
if not __debug__:
    raise RuntimeError("Enable assertions")
T=pi/2
p=1/T
r=b.sqrt()
d=2*b
m=5*10**14
lam=A('1.85')
u=A('.96')
a=A('.94')
w=A('4.13')
L=64
def R(t):
    return t*(u/(a*a+t)+w/(L*L+t))
assert sum(1 for _ in parts)==232
assert a>0 and u+w<A('5.1')
for j,cost in enumerate(('1.09','4','7'),1):
    assert factorial(j)*(u/a**j+w/A(L)**j)<A(cost)
assert 1+lam*r<A('1.004')
assert abs(2-pi*pi/3)+657*A('1.01')*b<2
assert lam**2/2+A('1.01')**3/3<3
assert R(3030)>A('2.65') and A('.1')**2/b>3030
assert 2+20000*b-A('2.65')<-A('.505')
assert R(30)>A('.96') and A('.01')**2/b>30
assert 20000*b+A('37.5')*(d*d+A('.01'))<A('.442')
assert R(A('1.12'))>A('.53')
assert A('.845')*a*a+(A('.845')-A('.3528')*a*a)**2/(4*A('.3528'))<u
assert 1-A('.84')*A('1.12')>2*b
assert A('.84')*A('1.005')<A('.845')
assert 2*A('1.005')+A('1.005')**3/2<4

# The narrow part of the displaced edge.
rad=A('.002')
assert d*d+A('1.12')*b<rad**2
assert 2*T**3>2813*rad and T>38*rad
assert 6+6*A('2.65')/A('1.5')**2<A('13.5')
assert d1+abs(d3)+abs(d5)+abs(d7)+sum(z for _,z in parts)<2
assert A('.4')*(1+A('.4')**2).sqrt()/(1-A('.4')**2)<1
assert slope/2>A('.55') and H>409
assert -pi*pi+6*pi*pi*32/(H*H*A('.55'))<-9
assert 18/A('.5')**3<150 and 9>A('150')*rad
assert 32*b<1
print("PASS minimum and displaced edge",b.str(17))

# Excess energy, truncated contour and descent.
v0=A('.08')*r
assert v0>A('.00014')
assert A('.999')*T/3>A('.52') and 1-(T*A('.01'))**2/6>A('.999')
assert A('.55')*v0*v0/b+A('1.004')/(T-38*v0)<A('.645')
assert 1/(p-A('.645')*b)<A('1.571') and A('.645')*b<A('.52')*A('.01')**2
assert 2*A('1.571')*A('.645')**A('1.5')/(3*A('.52').sqrt())<A('.753')
assert A('.46')*A('.76')>A('.34')
gap=(A('.007')-A('1.44')*r)*b*r
assert m*gap>2 and (10*m*m/(A('.001')*b)).log()<m*gap
assert T-38*A(".01")>1
assert 2*T**3/3+300*A('.01')<6
assert 10+A('1.004')*6<17
assert A('.7')*T*T+17*r/A('.08')<A('2.5')
assert A('.7')*T*T+87*b/A('.01')<A('2.5')
v=A('.00014')
assert m*v>A('6.99e10')
assert A('1.7')+300*v*v+2500*(v*v+A('1e-6')).sqrt()<5
ell=1/(m*v).sqrt()
assert 7*ell+6*ell**2+5/(A('.54')*(m*v**3).sqrt())<A('.26')
assert 28*(-A('3.35')).exp()<A('.99')
print("PASS saddle cutoff, curvature and integral estimates")

for n,bound in ((10**15,'.60440288013'),(2*10**15,'.604402881'),
                (10**16,'.60440288313'),(2*10**16,'.6044028833'),
                (2*10**20,'.60440288352')):
    tau=n*b*b/2
    loss=lam*r+28*b+(A('3.35')+tau.log()/2)/tau
    assert 2*b<loss<A('.005') and tau>5290
    exponent=((2*pi).log()-1+b*(1-loss))/(2*A(2).log())
    assert exponent>A(bound)
    print("PASS",n,"eta",loss.str(14),"exponent",exponent.str(18))

