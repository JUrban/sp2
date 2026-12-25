"""Directed checks of the scalar inequalities in the two-neighbor criterion."""
from flint import arb, fmpq as Q, ctx
if not __debug__: raise RuntimeError("Enable assertions")
ctx.prec=128
pi=arb.pi()
r=arb(2).sqrt()/2
c=pi/16-Q(1,8)
def C(x):
    return (x.acos()-x*(1-x*x).sqrt())/4
def z_bound(x):
    return 2*(x*x-Q(1,4))/(x**3*(Q(3,2)-x*x).sqrt())
u=arb(Q(14,25))
b=arb(Q(17,125))
checks=[
    pi/24-c,
    pi/24-C(u),
    pi/24+b/6-C(arb(Q(1,2))),
    Q(17,10)-z_bound(arb(Q(4,5))),
    Q(213,100)-z_bound(arb(1)),
    arb(Q(3,4)).acos()+12*c-pi/2,
    (r/2).acos()+6*c-pi/2-Q(11,50)*(1-r),
    r-u-b,
    Q(11,50)*(1-r)+(r-u)/2-b,
]
for x in checks:
    assert x>0,x
print('PASS',len(checks),'positive margins, smallest',min(checks))
