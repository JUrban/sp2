"""Directed scalar checks for the weighted Taylor estimate."""
from flint import arb, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128


def a(x):
    return arb(str(x))


w=a('1e-10')
m=a('2e-8')
assert 120*m<a('.0005')
assert 6*m+w<a('.0005')
assert 8*m<a('1.55e-6')
assert a('3.53').exp()*a('.004')**57<a('.09')**120
radius=a('1.55e-6')
assert 38*2*m<radius
assert 1/(1-2600*radius)-1<a('.0041')
assert 2600/(1-2600*radius)**2<3000
assert (a('.042')+a('.0041')+a('1.005')/38)/a('.958')<a('.076')
assert a('.042')-a('.0041')-a('1.005')*a('.005')>a(1)/31
assert a('1.005')*31*a('1.005')<38
assert a('1.005')*31*3015<95000
assert 95000*2*m<a('.005')
assert a('1.005')/a('.958')<a('1.05')
assert a('.076')*a('6.75')*a('1.05')**2<a('-.55').exp()
assert a('.99')**2*a('.00024')/a('.6')>a(-10).exp()
assert 600*w+34*m+(a('.00001')-w)*(a('1.03')*a('.8').sqrt()).log()<0
assert 2<a('.02').exp()**200
assert 104<a('4.94').exp()
print('PASS sharper constants')
g=(2/a(3).sqrt()-1)/2
rate=((1+g)*(1+g).log()-g*g.log()-a('1e-8'))/a(2).log()
print('Kissing limsup upper in bits',rate.str(25))
