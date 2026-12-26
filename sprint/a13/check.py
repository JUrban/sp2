"""Directed interval checks for the displacement split and moving edge."""
from flint import arb, ctx
ctx.prec = 200
A = arb
pi = A.pi()

def show(label, value):
    print(label, value.str(17))

c = A('.56')
s = (1-c*c).sqrt()
assert ((1+s)/(1-s)).log() > 2
u = (1-s)/(2*s)
ratio = c*(1-c)/(2*u*s**3)
show("Entropy ratio at .56", ratio)
assert ratio > 2 and (1+s)/(c*(1+c)) > 2
assert ratio.overlaps((1+s)/(c*(1+c)))
c = 1-A('.318')/A('.72')
u = (1/(1-c*c).sqrt()-1)/2
B = 2*((1+u)*(1+u).log()-u*u.log())
show('B(.72)', B)
assert B < A('.684')
assert A('.95')*A('1.004') < A('.957')
D = A('4.075')
C = (D-1/D)/4
shift = A('.72')*(C-A('.91'))+(1-A('.0081')*D).log()
show('C', C)
show('shift margin', shift)
assert C > A('.957')
assert shift > A('.0005')
assert A('.72')/4-A('.0081')/(1-A('.0081')*A('4.237')) > 0
assert 2+A(5).sqrt() < A('4.237')
x0 = A('4.136')
assert x0-1/(4*x0)>D
t = (-2*pi*(A('6.499')-x0)).exp()
assert t < A('4e-7')
coeff = (pi/(A('.4999998')*x0**2)*(1+t)/(1-t)**3 *
         ((1/pi**2-2/pi**3)/2+A('2e-7')))
show('Poisson coefficient', coeff)
assert coeff < A('.0068')
Y = A('6.5')
dlo = 2/(1+(-pi*Y).exp()) - A('1e-30')*(pi*13).exp()
dhi = 2 + A('1e-30')*(pi*13).exp()
assert dlo > A('1.9999') and dhi < A('2.0001')
assert 2*(-pi*Y).exp()+13*A('1e-30') < A('1e-8')
aY = A(1,A('1e-8'))
assert abs(1/aY-1)*13+(13*dhi*(-pi*Y).exp())**2*13/aY**3 < A('1e-5')
assert Y**2*dhi*(-pi*Y).exp()/aY**2 < A('1.2e-7')
assert dlo**2/(2*aY**2) > A('1.99')
GB = A('.00136')/A('1.9999')*(pi*(2*x0+A('.00002')-Y)).exp()
show('G/B', GB)
assert GB < A('.179')
assert (A('.9999')-A('.179')-A('.810081'))*A('1.99') > A('.02')
U = A('7.5')
E = U**2*(-2*pi*U).exp()
show('E(7.5)', E)
assert E>A('1.9e-19')
print('OK')
