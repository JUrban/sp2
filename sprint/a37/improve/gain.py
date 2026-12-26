"""Directed change to the detour and crossing constants."""
from packet import A,D,g
pi=A.pi()
Y=A('2.13758')
t=(-pi*Y).exp()
x=(Y+t/2)/(1-2*Y*t)
C=(1+t*t)*(1/pi-(Y+1/(3*pi))*t*t/3
                      -(1+t*t).log()/(4*t)+(1-2*Y*t).log()/(2*t)+Y)
c=A('.3124486')
assert x-1/(4*x)>D
assert C>c
print('midline',x-1/(4*x),C)
R=(1+D*D).sqrt()
assert R<A('2.267') and D/R>A('.897')
assert R-D<A('.233')
assert A('1.01')*A('.233')<A('.236')
assert 2*A('.99')*A('.897')*A('1.48')>2*A('1.267')+A('.01')
assert A('1.2')*A('.233')<(D-1-A('.005'))/2
u=A('.04'); T=A('.001213')
assert t<T
assert (pi*Y).tanh()>A('.99999')
a=(pi*Y).cosh()
assert 412<a<413
assert Y+(1/a**2-A('.69').log())/(2*pi*A('.99999')) < A('2.4')
assert (A(412)/56)**2-1 > 49
assert (A(14)*A('1e-6')*pi).tan()<A('.00005')
radii=[('.000111','.024'),('.000961','.057'),('.01618','.14'),('.000767','.042')]
bound=c/a*(1+2*sum(A(d)/A(r) for d,r in radii))
assert bound<A('.0012')
slope=1+4*sum(A(d) for d,r in radii)
assert (pi*A('.0001')).cos()/slope>A('.9')
v=(A('55.67')/412)**2
mult=(1+A('1.25')*v)/((1-v)**2*(1-v).sqrt())
assert A('55.67')*mult<60 and A('2.6')*mult<3
assert (pi*A('1.5')).cosh()<A('55.67') and (pi*A('.51')).cosh()<A('2.6')
assert A('.6')/(pi*A('.69')*(2*pi).tanh())<A('.3')
assert A('2.4')**2+A('.54')**2<(1-T*T)/(2*pi*T)
assert 1/(Y*Y+A('.25'))<A('.208')
assert (A('.208')*u).exp()<A('1.01') and 1/A('1.01')>A('.99')
assert (pi*u).cos()>T
assert (1-pi*(2*Y*Y+A('.5'))*T)*(1+1/(4*A('2.42')**2))>1
assert (A('2.4')+T/2)/(1-A('4.8')*T)<A('2.42')
assert Y/(A('2.4')**2+(A('2.4')**2+u**2)**2)>A('.05')
assert pi*pi*T*(1+T*T)/(1-T*T)**2<A('.013')
assert A('1.48')*A('.208')<A('.31')
curvature=(2*pi*T+(5*pi**2+4*pi)*5*T*T/(1-5*T)+((5*pi+2)*T/(1-5*T))**2
                +2*pi*pi*T*T/(1-T*T)**2+2*pi*T**3*(1+3*pi*A('2.5'))/(1-T*T)**2)
assert curvature<A('.009')
d=A('.208')*u/2
assert d.sinh()/d<A('1.00001')
loss=A('1.00001')*((Y*Y+A('.25')+u*u)*(1+T*T)).sqrt()/((1-5*T)*(Y*Y+A('.25')))
assert loss<A('.46')
assert A('.0045')+A('.46')**2/(2*(1-(A('.46')*u)**2))<A('.111')
assert A('.111')*413/(c*(pi*A('.99999'))**2)<A('16.8')
assert (1+5*T)/(Y*(1-T))<1
print('bounds',bound,curvature,loss)
b=pi*c*slope/(2*a*a)
assert A('1.36e-6')<b<A('7e-6') and b*b*10**12>A('4.45')
assert (2/pi)*(1-b)>A('.6366')
print('slope',b)
for m in (10**12,2*10**12,10**13,10**14,10**15,10**16,10**20):
 tau=m*b*b
 eta=A('3.65')*b.sqrt()+112*b+(A('3.35')+tau.log()/2)/tau
 print('n',2*m,'gain',(1-eta)*b/(2*A(2).log()))
assert R<A('2.266')
assert A('1.23')*A('.99')>D-1+A('.01')
assert A('.99')*A('1.897')*A('1.23')>A('2.309')
print('Reduced off-axis slope 1.23 passes')
