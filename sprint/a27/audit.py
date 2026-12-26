"""A second check of algebra, thresholds and exponent conversion in a06."""
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import os

from flint import arb, ctx
import sympy as sp

if not __debug__:
    raise RuntimeError("Enable assertions")


def identities():
    g, z = sp.symbols("g z")
    a = z/(1+2*z)
    R = (2+2*g+z)*(2*g-z)/((1+2*g+z)*(1+2*g-z))
    eta = (1+2*g+z)*(2*g-z)/((2+2*g+z)*(1+2*g-z))
    x = eta*(1+g)/g
    A = 4*g*(1+g)
    S = A/(1+A)
    Z = z*(1+z)
    W = a*a/R+2*a*(1-a)+(1-a)**2*R
    den = (2*g-z)*(1+2*g-z)*(1+2*g+z)*(2+2*g+z)
    assert sp.cancel(W-S*(1+x)**2/(4*x)) == 0
    assert sp.cancel(W-S-Z**2/((1+A)*den)) == 0
    assert sp.cancel(W-1-(2*Z-A)/den) == 0
    assert sp.cancel(x-(1-z/(2*g))-z*(2*g-z)*(2*g+z+3) /
                     (2*g*(1+2*g-z)*(2+2*g+z))) == 0
    print("Rational identities PASS")


def series():
    # log 2 by log((1+t)/(1-t)) and the omitted tail as a geometric sum.
    t = Q(1,3)
    l2 = sum(2*t**k/k for k in range(1,34,2))
    assert Q('.69314718') < l2
    assert l2+2*t**35/(35*(1-t*t)) < Q('.69314719')
    def exp_interval(r):
        part = term = Q(1)
        for k in range(1,45):
            term *= r/k
            part += term
        assert 0<r<45
        return part,part+term*r/(45-r)
    m = Q('2e-9')
    g, G = Q('.06'),Q('.078')
    s2 = 4*G*(1+G)/(1+2*G)**2
    assert s2*9/8 < Q('.30')
    assert Q('.30')**2*Q('1.30')*27/4 < 1
    assert 2*Q(27,4) < exp_interval(Q(3))[0]
    assert (1+2*G)*Q('.00075')*4<Q('.004')
    assert (2*g-Q('.0015'))/(1+2*(2*g-Q('.0015')))>Q('.09')
    assert exp_interval(Q('3.6'))[1]*Q('.004')**57 < Q('.09')**120
    assert 120*m<Q('.0005') and 6*m<Q('.005') and 8*m<Q('1e-6')
    assert 1/(Q('.0005')-Q('1e-5'))<2100
    assert 1/(Q('.05')-Q('1e-5'))<30
    c = 2100+15*30
    R = Q('1e-6')
    assert 200*m<R and c*R/(1-c*R)<Q('.003')
    assert c/(1-c*R)**2<3000
    assert (Q('.043')+Q('1.003')/100)/Q('.96')<Q('.06')
    inv = 1/(Q('.037')-Q('1.003')/100)
    assert 2*Q('1.01')*inv*Q('1.003')<100
    assert 2*Q('1.01')*inv*3030*2*m<Q('.01')
    neg = Q('.06')*Q(27,4)*(Q('1.003')/Q('.96'))**2
    assert neg * exp_interval(Q('.8'))[1] < 1
    assert 1/(2+4*g)/(1+g)-1/(2+4*G)/G < -5
    assert Q('.8')*exp_interval(Q('.25'))[0] > 1
    assert 2*g/(g-Q('.00001'))<Q('2.0004')
    assert Q(99,97)<Q('1.03') and Q('2.0004')-Q('.9999')/Q('1.03')<Q('1.03')
    assert 2*10**20 < exp_interval(Q(5))[0]**10
    assert Q('1.03')**2*Q('.8') * exp_interval(608*m/Q('1e-5'))[1] < 1
    assert Q('.6')*m>Q('1e-9')
    print("Exact rational inequalities PASS")


def rates():
    ctx.prec = 200
    a = arb
    def sign(r):
        return -4*r*r.log()-(1+r)**2*(1-r*r)/(1+r*r)
    def derivative(r):
        return -4*(1+r.log())-2*(1+r)*(1-r*r)/(1+r*r)+4*r*(1+r)**2/(1+r*r)**2
    # Positive F' down to 0 via a crude inequality, then interval subdivision.
    assert -4*(1+a('.15').log())>a('2.30')
    for j in range(150,270):
        assert derivative(a(j).union(a(j+1))/1000)>0
    assert 2-a(3).sqrt()<a('.27')
    lo,hi = a('.06'),a('.06125')
    def r(g):
        return (g/(1+g)).sqrt()
    assert sign(r(lo))<0<sign(r(hi))
    for _ in range(110):
        mid = ((lo+hi)/2).mid()
        value = sign(r(mid))
        if value>0:
            hi=mid
        else:
            assert value<0
            lo=mid
    def H(g):
        return (1+g)*(1+g).log()-g*g.log()
    def packed(g):
        return H(g)+((1-2*r(g)/(1+r(g)**2))/2).log()/2
    def bits(y):
        return y/a(2).log()
    kg = 1/a(3).sqrt()-a(1)/2
    pg = lo.union(hi)
    saving = a('1e-9')
    assert a('.06')<kg<a('.078')
    assert bits(H(kg)-saving)<a('.401413544644')
    assert bits(packed(pg)-saving)<a('-.599055765')
    print("Classical optimizing gamma",pg.str(27))
    print("Classical packing log2 rate",bits(packed(pg)).str(27))
    print("Classical kissing log2 rate",bits(H(kg)).str(27))
    print("Packing rate after 1e-9",bits(packed(pg)-saving).str(27))
    print("Kissing rate after 1e-9",bits(H(kg)-saving).str(27))


def replay():
    root = Path(__file__).resolve().parents[2]
    base = root/'sprint'/'a06'
    for program, reference in [('explicit','explicit'),('verify','replay'),
                               ('audit','audit'),('compare','comparison')]:
        obtained = subprocess.check_output(
            [sys.executable,'-B',str(base/(program+'.py'))],cwd=root,
            env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
        assert obtained==(base/(reference+'.log')).read_bytes()
        print(program,'matches',reference+'.log',flush=True)


if __name__ == '__main__':
    identities()
    series()
    rates()
    if '--replay' in sys.argv[1:]:
        replay()
