"""Directed margins for low.md, python-flint 0.9.0."""
from flint import arb as A,ctx
if not __debug__:raise RuntimeError('Assertions required')
ctx.prec=140
pi=A.pi()
M=A(10**14)
l,h=A('1.36e-6'),A('7e-6')
v=A('.000699')
u=A('.00265')
T=pi/2
assert pi*A('.30')/(2*(pi*A('2.25')).cosh()**2)>l
assert 1/(2*(pi*2).cosh()**2)<h
assert l.sqrt()*A('.6')>v and h.sqrt()<u
def loss(b,m):
    t=m*b*b
    return (5+t.log()/2)/t
def eta(b,m):
    return A('5.2')*b.sqrt()+650*b+loss(b,m)
split=A('1.7e-6')
for a,b in [(l,split),(split,h)]:
    assert A('5.2')*b.sqrt()+650*b+loss(a,M)<A('.05')
assert (1-h)/T>A('.6366')
assert A('5.2')*u+50*h<A('.015')
assert 132+A('5.2')**2/2<150
assert A('5.1')*A('.01')**2/(A('1.7')**2*h+A('.01')**2)>4
assert 2*T**3/3+300*A('.010001')<A('5.60')
assert 88+300/A('1.5')+6*A('5.60')/A('1.5')**2+2*(2/A('1.5'))**3<310
assert 2*T**3/3+600*h+300/A('.18')*A('1.7')**2*h<A('2.63')
assert A('2.63')/pi<A('.84')
assert A('.84')*A('1.05')<A('5.1')/(2*A('1.7')**2)
assert (A('.55')*A('.6')**2+A('1.01')/(T-38*A('.6')*u))<A('.87')
assert 4*A(3).sqrt()*A('.87')**A('1.5')/3<2
assert 6*M*M*(-M*(A('.2')*l.sqrt()**3-l*l)).exp()<A('.01')*l
assert 2*T*T/3+300*A('2.02')*h+(88+300/T)/90+24*h+7*u<6
assert (88+300/T)/A('.09')+30<4000
ell=(M*v).rsqrt()
assert 21*ell+30*ell**2+100*(6+4000*v)/(6*(M*v**3).sqrt())<A('.81')
assert 4/ell*(-A('5e-10')*M*v).exp()<A('1e-8')
assert 2/(A('2.25')*l*l*M)<A('.0049')
assert (A('.92')*(pi/A('1.25')).sqrt()-A('.811'))/(2*pi)>A('.09')
assert A('2.015')**2*(1/(A('1.98')*l*l*M)).exp()<A('4.1')
assert (4/l**2)*(-A('.495')*A('.985')**2*l*l*M).exp()<1
d=A('.5')/M.sqrt()
assert d<A('.037')*l and (2*d+d*d).exp()/(1-A('.037')/A('1.5'))**2<A('1.1')
assert A('1.1')*A('.375').exp()/pi*(pi/A('.09')).sqrt()<A('3.02')
assert 200*d+31*d*d*A(10**6)<A('.0001')*A('.24')
assert A('4.1')*(6*A('4.21')+1/(l*M.sqrt()))<105
assert 105*(-A(5)).exp()<A('.71')
print('PASS low slit margins')
def sample(Y,c,d):
    Y,c,d=map(A,(Y,c,d))
    t=(-pi*Y).exp()
    x=(Y+t/2)/(1-2*Y*t)
    assert x-1/(4*x)>d
    b=pi*c/(2*(pi*Y).cosh()**2)
    print('Y',Y.str(8),'b',b.str(13))
    for m in (M,A(10**15),A(10**16),A(10**20)):
        gain=(1-eta(b,m))*b/(2*A(2).log())
        print('m',m.str(3),'gain',gain.str(15))
sample('2.2238','.31406243','2.1215')
sample('2.237','.313','2.135')
