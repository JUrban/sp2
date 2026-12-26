"""Arb enclosures for curved half-strip interpolation."""
from flint import arb as A, ctx
ctx.prec=130
pi=A.pi()
x0=A('3.972')
h=A('.059')
Y=A('6.132')
δ=A('.0000002','.0000002')
H=A('.5')-δ
C0=A('1.118')*(1-A('.117')-A('.058')+A('.117')*A('.058')/2)
assert C0 < A('.92615')
assert x0+h-1/(4*(x0+h))>A('3.96')
assert pi*h/H<A('.371')
# Left-edge profile with theta=pi*u.
N=10000
I=A(0)
for i in range(N):
    u=A(2*i+1,1)/(2*N)
    sn,cs=(pi*u).sin_cos()
    x=x0-h*cs
    y=δ+H*u+h*sn
    D=x-y*(1-y)/x
    rho=(1+(1-2*y)/(x*x+y*y)).sqrt()
    assert D>A('3.8')
    assert rho*(D-1/D)/4 > A('.92615')
    I += ((A('.25')-abs(A('.25')-y))**2/x**2)*sn/N
t=A('1.4e-6')
C=pi/H*(1+t)/(1-t)**3*I
print('Integrated coefficient', C.str(14))
assert C < A('.00666')
assert (-2*pi*(Y-A('.00002')-x0)).exp()<t
assert h*t<A('1e-7')
assert pi/H*h*t<A('1e-6')
assert A('1.00001')*(1-3*(A('4e-7')/3)**2)>1
err=A('1e-16')
e=(-pi*Y).exp()
v=(pi*(Y+1)).exp()*err
assert 2/(1+e)-v>A('1.9999') and 2+v<A('2.0001')
assert 2*e+8*err<A('1e-8')
ay=A(1,A('1e-8'))
assert abs(1/ay-1)*8+(8*A('2.0001')*e)**2*8/ay**3 < A('1e-5')
assert Y**2*A('2.0001')*e/ay**2<A('4e-7')
assert A('1.9999')**2/(2*ay**2)>A('1.99')
r=A('.00666')/A('1.9999')*(pi*(2*x0+A('.00002')-Y)).exp()
print('Relative correction', r.str(14))
assert r < A('.99')
assert A('.99999')-A('1.00001')*A('.99')**2-2*A('.99')*A('.01')>0
assert -A('1.00001')*A('.99')**2+2*A('.99')**2-A('.999')<0
assert A('1.99')*A('.999')>A('1.98')
assert A('1.98')*Y**2*e**2<A('1e-6')

def moment(j):
    k=j*pi
    def primitive(x):
        return (x*x+2*x/k+2/k**2)/k
    return primitive(Y)-(-k).exp()*primitive(Y+1)

B=A('3.96')*pi*e**3*(moment(3)-2*moment(4)+moment(5))
b=A('4.25e-25')
bits=A('.99')*b/(2*A(2).log())
print('Poisson derivative lower estimate', B.str(14))
print('Bit gain', bits.str(14))
assert 16*b<err
assert B>A('4.27e-25')>b
assert bits>A('3e-25')
print('OK')
