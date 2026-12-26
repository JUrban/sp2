"""Scalar inequalities for a mixed four-space. See mixed.md."""
from fractions import Fraction as F
if not __debug__:
    raise RuntimeError("Enable Python assertions")
a=F(39,25)

def p(t):
    return 4*a*(a+2)*t*(1-t)/(a*(a+4)+16*t*(1-t))


def slab(l,u,r,b,v):
    # Check existence of alpha in [0,100] satisfying all linear conditions.
    lo,hi=0,100
    k=int(20*u)
    f=KNOTS[k][1]+(20*u-k)*(KNOTS[k+1][1]-KNOTS[k][1])
    for h in (0,b):
        R=r+v*l-h*u*u
        E=C-h*p(u)/2
        G=v*(1-l)-h*u*(1-u)
        assert R>0 and E>0
        lo=max(lo,G/R)
        for t,y in KNOTS[:k+1]+[(u,f)]:
            x=t*t-R*p(t)/E
            z=y-t*t-G*p(t)/E
            if x>0:
                hi=min(hi,z/x)
            elif x<0:
                lo=max(lo,z/x)
            else:
                assert z>=0
    assert lo<=hi,(l,r,b,v,lo,hi)


def scalar(suffix,budget):
    global C,KNOTS
    C=budget
    values=[25*k*k for k in range(11)] + suffix
    KNOTS=[(F(k,20),F(v,10000)) for k,v in enumerate(values)]
    m=F(4,5)
    for t,y in KNOTS:
        assert t*t<=y<=t
        if t<1:
            assert y-t*t>=(t*t-F(7,10)*p(t))/49
    for r,b,v in [(3,4,4),(F(13,5),2,4),(F(16,9),1,4),(a,0,4),(3,0,2)]:
        assert (r+v*m-b*m*m/2)*p(m)>C*m*m
        for j in range(800,980):
            slab(F(j,1000),F(j+1,1000),r,b,v)
    print("Scalar conditions passed on 900 slabs")



if __name__=="__main__":
    scalar([3035,3650,4325,5050,6050,7400,8300,8950,9500,10000], F(19,9))
    scalar([3035,3650,4325,5050,5890,7000,8250,8900,9500,10000], F(14,9))
