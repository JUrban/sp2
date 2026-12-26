"""Directed checks on numerical inequalities used in explicit.md."""
from flint import arb,ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128
def a(x):
    return arb(str(x))

glo,ghi=a('.060'),a('.078')
tau=a('.30')
assert 4*ghi*(1+ghi)/(1+2*ghi)**2 < a('.253')
assert a('.253')*a('1.5')**2/2 < tau
assert a('6.75')*tau**2*(1+tau) < 1
assert 2*a('6.75')<a(3).exp()
assert a('1.156')*a('.00075')/a('.25')<a('.004')
assert a('.1185')/(1+2*a('.1185'))>a('.09')
assert a('3.6').exp()*a('.004')**57 < a('.09')**120
M_over_n=a('2e-9')
assert 2*60*M_over_n < a('.0005')
assert 4*2*M_over_n < a('1e-6')
assert a('.5')/((a('.0005')-a('1e-5'))/2)<2100
assert a('.5')/((a('.05')-a('1e-5'))/2)<30
assert 2100+15*30<2600
R=a('1e-6')
assert 1/(1-2600*R)-1 < a('.003')
assert 2600/(1-2600*R)**2 < 3000
assert 200*M_over_n < R
assert (a('.04')+a('.003')+a('1.003')/100)/a('.96')<a('.06')
assert a('.04')-a('.003')-a('1.003')*a('.01')>a(1)/40
assert 2*a('1.01')*40*a('1.003')<100
assert 2*a('1.01')*40*3030<260000
assert 260000*2*M_over_n < a('.01')
assert a('1.003')/a('.96') < a('1.05')
assert a('.06')*a('6.75')*a('1.05')**2 < a('-.8').exp()
assert a('.25')/(a('.5')+glo)/(1+glo)-a('.25')/ghi/(a('.5')+ghi)<-5
assert a('-.25').exp()<a('.8')
assert 2*glo/(glo-a('1e-5'))<a('2.0004')
assert a(99)/97<a('1.03')
assert a('2.0004')-a('.9999')/a('1.03')<a('1.03')
assert a('2e20')<a(50).exp()
assert 304*M_over_n+a('1e-5')*(a('1.03')*a('.8').sqrt()).log()<0
assert a('.6')*M_over_n>a('1e-9')
print('PASS constants in explicit.md')
kissing=(2/a(3).sqrt()-1)/2
assert glo<kissing<ghi
rate=((1+kissing)*(1+kissing).log()-kissing*kissing.log()-a('1e-9'))/a(2).log()
print('Kissing limsup upper in bits',rate.str(25))
