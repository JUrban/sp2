"""Exact arithmetic for the three-radius transfer. Uses the supplied moment and turn routines."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
from math import comb
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"external/alexlegeartis_SpherePackings/research"))
from vertex_transfer_20261225.verify import exterior, turns

if not __debug__:
    raise RuntimeError("Enable assertions")
def radii(n):
    return [2-F(2,j+1) for j in range(n+1)]

def transfer(n,H,e):
    b,c,a = radii(n)[-3:]
    x = 1+e/4
    assert 4-x-b>0
    M = x+(2-x)**2/(4-x-b)
    assert a<H<=M<2
    t = 1-H/2
    coeff = e/(M-a)
    kc = coeff*t*(n-1)/n**2
    kb = coeff*t*t*(n-2)/(n-1)
    assert 0<kb<kc<1
    return kb,kc

def minimum_slope(n,R,H):
    r = radii(n)[:n-2]
    assert r[-1]<R<H
    S = sum((R-a)/(H-a) for a in r)-F(1,2)
    assert S>2 and S*(S-1)>F(3*(n-2),8)
    return S

def small(n):
    b,c,a=radii(n)[-3:]
    H,e,R,goal,li = map(F, {
        5: ("1.708","1.25","1.69","5.13e-10","0.504437299023206166"),
        6: ("1.765","1.8","1.67","1.64e-6","0.400340550250618")
    }[n])
    turns(n,H)
    minimum_slope(n,R,H)
    kb,kc=transfer(n,H,e)
    Q=b+2*(2-b)**2/(4-b)
    assert a<Q<H and c<R<Q and (4-b)**2<8
    bb,cc=b+kb*(Q-a),c+kc*(Q-a)
    z=min(R,cc)
    assert b<bb<c<z<Q
    def A(y,order=30):
        return exterior(n,y,R,order) if y>R else F(0)
    guaranteed=A(Q)*(Q-b)/(Q-bb)*(Q-c)/(Q-z)*(1+(cc-z)/(Q-z))
    assert guaranteed>goal
    hi=4-4/H
    surplus=A(H)-goal
    assert surplus>0 and c<hi<H
    N=20
    grid=[a+(Q-a)*i/N for i in range(N+1)]
    losses=[(y-b)*max(0,goal-A(x,15)) for x,y in zip(grid,grid[1:])]
    for i,y in enumerate(grid[1:]):
        B=4-4/(4-4/y)
        assert B<c
        w2=min((z0-B)*(H-z0) for z0 in (c,hi))
        assert w2>0 and 4*w2*surplus**2>(4*max(losses[i:]))**2
    return li*(1-goal)

def seven():
    b,c,a=radii(7)[-3:]
    Q,H,H1,R=map(F,("37/21","1.8","1.814","1.62"))
    minimum_slope(7,R,H1)
    s=minimum_slope(7,R,Q)
    assert Q-a==F(1,84)
    kb,kc=transfer(7,H,F(2))
    _,kc1=transfer(7,H1,F("2.4"))
    assert (kb,kc)==(F(1,3),F(24,49))
    d,e=b-R,c-b
    assert d>0 and e==Q-c==F(1,21)
    # Derivative ratios via monotone weighting by fifth powers.
    alpha,beta=F(".86"),F(".48")
    def moment(p,h,i):
        return sum(F(comb(5,k),h*(k+i)+1)*p**k for k in range(6))
    p=e/(d+e)
    assert moment(p,2,0)>(1+alpha)*moment(p,2,1)
    p=2*e/d
    assert (1+alpha)*(moment(p,1,0)-moment(p,1,1))>beta*moment(p,1,1)
    lam=F(".26")
    assert alpha>(1+lam)/2
    assert (alpha-(1+lam)/2)*kc+beta*kb>=lam
    assert alpha*kc1>lam and H1-H>=lam*(H-a)
    F0=F(".0002805474856")
    xu2=d/6+e*(F(1,9)+F(1,15))
    x2=d*d+2*d*e*F(2,3)+e*e*(F(2,5)+F(2,9))
    J=s*F0*xu2/x2
    gain=J*lam*(Q-a)
    U=F(".316373955")
    vmin=16*F("3.14")**3/105
    quad2=(U/vmin)**4*(4*F(22,7)/7)**7*F(16803837047543,200000000000000)**2
    assert quad2<F(".01")**2
    h=gain/F("1.01")
    assert 0<h<1
    assert (1-h)*(1-F0)-h*(1-h)*F(".01")>1-F0-gain
    return U*(1-h)

claims={
 5:("0.504437298764430","0.504437298798732"),
 6:("0.400339893692116","0.400339961750010"),
 7:("0.316372279971182","0.316373915453256")
}
if __name__=="__main__":
    with localcontext() as ctx:
        ctx.prec=40
        for n,(new,old) in claims.items():
            value=small(n) if n<7 else seven()
            assert 0<value<F(new)<F(old)
            print(n,"PASS",D(value.numerator)/D(value.denominator),"<",new,"<",old)
