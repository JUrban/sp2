"""Rigorous squared-radius transfers for 5D and 6D packings. Run with assertions."""
from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'flags'))
from feedback import Q, rat, lower as catalan, minimum_slope
if __package__:
    from .turns import turns
else:
    from turns import turns


def lower(n,q,R,b,c):
    """Lower comparator exterior fraction by §4 of README.md."""
    if n==5 or c<=R:
        return catalan(n,q,R,b,c)
    assert n==6 and b<R<c<=q
    N=20
    total=0
    for i in range(N):
        # Mean W in this interval. Apply Jensen before truncating.
        W=c+(q-c)*Q(3*i*i+3*i+1,3*N*N)
        product=1
        linear=diag=quad=z=z2=0
        for j,s in enumerate((0,1,Q(4,3),Q(3,2),b)):
            p=(W-R)/(W-s)
            product*=p
            if j<4:
                t=(4-j)*p
                linear+=t
                diag+=t*t
                z+=p
                z2+=p*p
                quad+=z*z+z2
        # Terms through degree two under uniform simplex measure.
        value=product*(1+linear/12+(linear**2+diag+2*quad)/336)
        total+=int(10**16*value)
    return Q(3*total,16*N*10**16)


PARAMS = {
 5: ('1.69','1.7345','1.75','0.4375','4.10e-8','5.965e-6','6.05e-7','0.504437299023206166'),
 6: ('1.67','1.7800','1.80','0.55','4.51e-6','2.77e-4','2.123e-5','0.400340550250618')
}

def verify(n, params=None):
    R,H,J,alpha,p,mu,A,li=map(rat,params or PARAMS[n])
    # Here b and c denote the minimum squared radii b_0 and c_0.
    b,c,a=[Q(2*j,j+1) for j in range(n-2,n+1)]
    q0=2*c-b
    assert a<q0<H<J<2 and 0<alpha<=min(Q(56,100),2-4/c**2)
    assert mu>0 and A>p>0
    boxes=turns(n,H)
    minimum_slope(n,Fraction(str(R)),Fraction(str(J)))
    if n==6:
        assert sum((R-j)/(J-j) for j in (0,1,Q(4,3),Q(3,2)))>3
    hi=4-4/H
    if n==5:
        assert alpha==2-4/c**2 and 2-4/hi**2 < Q(65,100)

    def G(d):
        return 2*(c+d)-4+4/(c+d)-q0 if n==5 else alpha*d
    assert hi-(4-4/hi)>H-hi
    W2=(hi-b)*(H-hi)
    assert lower(n,J,R,b,c)>A

    def bounds(x,y):
        """Lower bounds B and C valid throughout [x,y], by §1."""
        t=1-y/2
        L=4*(3-b)/(y-b)
        kb=L*t*t*Q(n-2,n-1)*2/y
        kc=L*t*Q(n-1,n*n)
        u=(1-(n-1)*t)/2
        v=1-x/2
        C=max(kc*(x-a), x*(1-(n-1)*v**3/(1-v)**2-2*u**3/(1-u)**2)-c)
        def round_down(v):
            result=Q(int(10**8*v),10**8)
            assert result<=v
            return result
        return lower(n,round_down(x),R,round_down(b+kb*(x-a)),round_down(c+C)),C

    def visit(x,y,short,depth=0):
        B,C=bounds(x,y)
        if short:
            z=4-4/y
            assert 0<=C<=z-c<=hi-c
            # The two tests from §3 pay for all-short and mixed polygons.
            loss=max(0,p-B+mu*(G(z-c)-G(C)))
            if B>=p+mu*(y-q0-G(C)) and (2*(y-b)*loss)**2 <= W2*(A-p)**2:
                return 1
        elif B>=A:
            return 1
        assert depth<22,(n,float(x),float(y),float(B),float(C),short)
        m=(x+y)/2
        return visit(x,m,short,depth+1)+visit(m,y,short,depth+1)
    ns=visit(a,H,True)
    nl=visit(H,J,False)
    print(n,'PASS',boxes,'turn boxes',ns,'short intervals',nl,'long intervals',
        'fraction',p,'endpoint',li*(1-p),float(li*(1-p)),flush=True)
    return li*(1-p)

if __name__=='__main__':
    if not __debug__: sys.exit('Enable assertions')
    assert verify(5)<rat("0.504437278341277")
    assert verify(6)<rat("0.400338744714737")
