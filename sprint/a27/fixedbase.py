"""Finite constants for fixedbase.md. The analytic estimates use sine.py unchanged."""
from window import q, ctx, constants, d

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec = 160
N0 = 10**10
w = q(1)/N0
h = q('.00047')
g0,g1 = q('.060'),q('.078')
smax = q('.253')
a,b = q('2.15'),q('.42')
rmax = q('.000051')


def root():
    assert h**3>w
    assert 4/(1+2*(g0-4*h*h))**3<3
    assert constants(g0)[1]-6*h*h>q('.45')**2
    assert constants(g1)[1]<smax
    assert 6*h*h<q('.00012')
    assert 3+8*smax<6 and 1/((1-2*w)*(1-4*w))<1+8*w
    assert 3+q.pi()**2*smax<6
    assert a/b<q('5.2') and 6*a<27 and (a/b)**2<27
    assert 12*a*b+4*a*a/b<70
    assert (70*h+27)*(q('5.2')*h).exp()-27<q('.11')
    assert (12*28+(smax+12*h*h)*28**2/4)*h*h<q('.001')
    assert 4*4/(1+2*g1)**3-6*h-smax*28>q('2.401')
    count = [0]
    def cover(l,r,depth=0):
        t = l.union(r)
        u = 1+b*t
        c = 2*a*(2+b*t)/u**2+2*a/u**3-(a*t*(2+b*t)/u**2)**2
        for i in range(8):
            x = g0 + (g1-g0)*q(i).union(q(i+1))/8
            s = constants(x)[1]
            if not 4*t/(1+2*x)**3-6*h+s*(c-q('.11'))>q('2.401'):
                assert depth<24,(l,r,x,c)
                mid = (l+r)/2
                cover(l,mid,depth+1)
                cover(mid,r,depth+1)
                return
        count[0] += 1
    cover(q(0),q(4))
    print("PASS root gap for S - tau^2 >= 2.4 n^(-2/3), strips",count[0])


def low():
    assert g0-w>q('.05999')
    assert g0-rmax-4*w>q('.059')
    assert q('.108')*h<rmax
    assert q('.108')-4*h*h>q('.10799')
    assert 3/q('.2')+3+400*rmax<20
    assert q(2)/(1-20*rmax)<q('2.01')
    # r*(S-A) lower bound.
    gap = q('2.4')*q('.10799')
    assert gap>q('.259')
    extra = q('2.01')*smax/q('.75')*(-1-q('.75')*q('.259')/smax).exp()
    assert extra<q('.117')
    assert gap-smax*(q('.5')+20*rmax)-q('.117')-q('.001')>q('.01')
    # Tail beyond S+64r/n.
    assert q('.10799')/h**2>10000
    assert 16+q(8)/10000<q('16.001')
    p = q('16.001')/q('.2')
    m = 64/smax
    assert 2*p+p*p*rmax<m-80-80*m*rmax
    # 4 sqrt(r) exp(-80r^2/n) < .001/r.
    z = q('80')*q('.10799')**2
    assert z/h>3
    assert 4*(q('.108')**(q(3)/2))*N0*(-z/h).exp()<q('.001')
    # j M = S/(2-S) M + 1.03r
    assert 2/((2-smax)*(2-smax-64*rmax))<q('.67')
    assert q('.67')*64*q('.00068')<q('.03')
    jmax = smax/(2-smax)*q('.00068')+q('1.03')*rmax+w
    assert 2*jmax+w<q('.005')
    assert 2*jmax+6*q('.00068')+4*w<q('.0045')
    # R(1)<6h_k
    assert ((1+g0)/g0).sqrt()<5
    assert 6*36*4*20/(q('.45')*q('.01')*q('.2'))<10**8
    print("PASS moment, negative part, tail, tilt, quotient and degree")


def gains():
    for N,c in [(10**10,'.000041'),(2*10**10,'.000058'),(10**11,'.000086'),
                (10**12,'.000106'),(10**13,'.000116'),(10**15,'.000122'),
                (10**18,'.000124')]:
        count = [0]
        def one(l,r,depth=0):
            x = l.union(r)
            mu = (x-q(1)/N)**2/9
            s = constants(x)[1]
            v = (s-q('.00012')).log()
            gain = (mu-q(8)/N)*(s/(2-s)*v+((2-s)/d).log())
            gain += q('1.03')*q('.108')*v/q(N)**(q(1)/3)
            gain -= (10**8*q(N)**(q(3)/2)).log()/N
            if gain>q(c):
                count[0] += 1
                return
            assert depth<24,(l,r,gain)
            mid = (l+r)/2
            one(l,mid,depth+1)
            one(mid,r,depth+1)
        one(g0,g1)
        print("PASS from",N,"saving",c,"boxes",count[0])


if __name__=='__main__':
    root()
    low()
    gains()
