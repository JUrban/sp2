"""Seven-dimensional exterior and density bound, requiring assertions."""
from fractions import Fraction
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'flags'),str(ROOT/'sprint/a02')]
from feedback import Q,rat,minimum_slope
from kernel7 import integral
from turns import turns

R,H,J,alpha,p,mu,A=map(rat,('1.62','1.804','1.86','.5','.000340','.008','.000665'))
b,c,a=Q(5,3),Q(12,7),Q(7,4)
q0=2*c-b

def density(p):
    # Local assembly from flags/direct7.md
    F0=rat('.0002805474856')
    U=rat('.316373955')
    vmin=16*rat('3.14')**3/105
    quad2=(U/vmin)**4*Q(88,49)**7*Q(16803837047543,200000000000000)**2
    assert quad2<Q(1,100)**2
    h=(p-F0)/rat('1.01')
    assert 0<h<1
    assert (1-h)*(1-F0)-h*(1-h)*rat('.01')>1-p
    return U*(1-h)

def bounds(x,y):
    # For q in [x,y], mean flag fraction and edge-radius excess.
    t=1-y/2
    L=4*(3-b)/(y-b)
    kb=L*t*t*Q(5,6)*2/y
    kc=L*t*Q(6,49)
    u=(1-6*t)/2
    v=1-x/2
    C=max(kc*(x-a), x*(1-6*v**3/(1-v)**2-2*u**3/(1-u)**2)-c)
    return integral(b+kb*(x-a),c+C,x),C

def verify():
    assert a<q0<H<J<2 and 0<alpha<=min(Q(56,100),2-4/c**2)
    assert mu>0 and A>p>0
    boxes=turns(7,H)
    minimum_slope(7,Fraction(str(R)),Fraction(str(J)))
    hi=4-4/H
    assert hi-(4-4/hi)>H-hi
    W2=(hi-b)*(H-hi)
    assert integral(b,c,J)>A

    def visit(x,y,short,depth=0):
        B,C=bounds(x,y)
        if short:
            z=4-4/y
            assert 0<=C<=z-c<=hi-c
            loss=max(0,p-B+mu*alpha*(z-c-C))
            if B>=p+mu*(y-q0-alpha*C) and (2*(y-b)*loss)**2 <= W2*(A-p)**2:
                return 1
        elif B>=A:
            return 1
        assert depth<22,(float(x),float(y),float(B),float(C),short)
        m=(x+y)/2
        return visit(x,m,short,depth+1)+visit(m,y,short,depth+1)
    ns=visit(a,H,True)
    nl=visit(H,J,False)
    print('7D PASS',boxes,'turn boxes',ns,'short intervals',nl,'long intervals',
        'fraction',p,'endpoint',density(p),float(density(p)),flush=True)
    return density(p)

if __name__=='__main__':
    if not __debug__: sys.exit('Enable assertions')
    assert verify()<rat("0.316355332002857")
