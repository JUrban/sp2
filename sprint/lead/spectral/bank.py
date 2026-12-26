"""Arithmetic of the four-pole slit. Run with python-flint and assertions."""
from flint import arb as A, ctx

if not __debug__:
    raise RuntimeError('Assertions required')
ctx.prec = 128
p = A.pi()
sq = lambda x: x*x
data = [('.042','.000111','.024'),('.0985','.000961','.057'),
        ('.2481','.01618','.14'),('.4699','.000767','.042')]
poles = [(A(x), A(y), A(z)) for x,y,z in data]
profile = [(A(v)/1000, A(x)/1000) for v,x in
           ((0,0),(150,108),(240,168),(290,194),(370,121),(450,63),(550,0))]
slope = 1+4*sum(d for b,d,r in poles)


def detours():
    cells = 0
    for (v0,x0),(v1,x1) in zip(profile,profile[1:]):
        def verify(a,b,depth=0):
            nonlocal cells
            assert depth<22
            t=a.union(b)
            v=v0+(v1-v0)*t
            x=x0+(x1-x0)*t
            r=x/v if v0>0 else A('.72')
            h=1+x*x-v*v
            coef=2*(1-r*r)-v*v*(1+r*r)**2
            # 1-|zeta|^4 = coef*v^2. Divide height/offset test by v^2.
            height=coef*(1+coef*v*v/2)*h*A('.99999')-4*A('.31')*r
            cost=A('16.8')*x*v*v/h**2
            ok=height>0 and h>A('.69') and x*v/(h*p*A('.99999'))<A('.04')
            for B,d,rmin in poles:
                dist=x*x+(v-B)**2
                ok=ok and dist>rmin*rmin
                cost+=d*(1/dist+1/(x*x+(v+B)**2))
            if ok and cost<A('.99999'):
                cells+=1
                return
            if depth==21:print('failed',v,x,ok,height,cost)
            verify(a,(a+b)/2,depth+1)
            verify((a+b)/2,b,depth+1)
        verify(A(0),A(1))
    print('Detour cover', cells, 'intervals. Slope factor',slope.str(14))


def bank():
    y=A('2.1736')
    t=A('.0011')
    assert (-p*y).exp()<t
    assert (p*y).tanh()>A('.99999')
    assert A('2.18727')+(A(1)/461**2-A('.69').log())/(2*p*A('.99999'))<A('2.4')
    assert 1/(y*y+A('.25'))<A('.202')
    assert (1-p*(2*y*y+A('.5'))*t)*(1+1/(4*A('2.42')**2))>1
    assert (A('2.4')+t/2)/(1-A('4.8')*t)<A('2.42')
    u=A('.04')
    assert (A('.202')*u).exp()<A('1.01')
    assert 1/(A('1.01'))>A('.99')
    assert 1/(A('2.4')**2+A('.54')**2)>2*p*t/(1-t*t)
    assert (p*u).cos()>t*t
    assert y/(A('2.4')**2+(A('2.4')**2+u**2)**2)>A('.05')
    assert p*p*t*(1+t*t)/(1-t*t)**2<A('.012')
    assert A('1.53')*A('.202')<A('.31')
    assert A('2.07')/(1+A('2.07')**2).sqrt()>A('.9')
    assert (1+A('2.105')**2).sqrt()<A('2.331')
    assert 2*A('.99')*A('.9')*A('1.53')>2*A('1.331')+A('.01')
    assert A('.23')+A('2.07')>(1+A('2.07')**2).sqrt()
    assert A('.553')/(A('1.998')*A('.25'))<A('1.2')
    curvature=(2*p*t+(5*p*p+4*p)*5*t*t/(1-5*t)+sq((5*p+2)*t/(1-5*t))
               +2*p*p*t*t/(1-t)**2+2*p*t**3*(1+3*p*A('2.5'))/(1-t*t)**2)
    assert curvature<A('.008')
    d=A('.202')*u/2
    assert d.sinh()/d<A('1.00001')
    loss=A('1.00001')*((y*y+A('.25')+u*u)*(1+t*t)).sqrt()/((1-5*t)*(y*y+A('.25')))
    assert loss<A('.451')
    assert A('.004')+sq(A('.451'))/(2*(1-sq(A('.451')*u)))<A('.106')
    assert A('.106')*483/(A('.312')*(p*A('.99999'))**2)<A('16.8')
    assert A('.314')/461*(1+2*sum(w/r for b,w,r in poles))<A('.0012')
    e=sq(A(56)/461)
    assert 56*(1+A('1.25')*e)/(1-e)**A('2.5')<60
    assert A('2.6')*(1+A('1.25')*e)/(1-e)**A('2.5')<3
    print('Bank curvature',curvature.str(9),'modulus quotient',loss.str(9))


def apply(Y,c,D):
    y,c=map(A,(Y,c))
    t=(-p*y).exp()
    a=(p*y).cosh()
    assert 461<a and a<483 and A('.312')<c and c<A('.314')
    lower=(1+t*t)*(1/p-(y+1/(3*p))*t*t/3
                   -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
    x=(y+t/2)/(1-2*y*t)
    assert lower>c and x-1/(4*x)>A(D)
    b=p*c*slope/(2*a*a)
    assert A('1.36e-6')<b and b<A('7e-6')
    print('Y',Y,'ratio',(x-1/(4*x)).str(12),'c',c.str(10),'b',b.str(13))
    for k in (14,15,16,20,24):
        tau=b*b*10**k
        eta=A('5.2')*b.sqrt()+650*b+(5+tau.log()/2)/tau
        gain=(1-eta)*b/(2*A(2).log())
        print('m=1e'+str(k),'gain',gain.str(15))


if __name__=='__main__':
    detours()
    bank()
    apply('2.17363','.3129091','2.07')
    apply('2.18727','.3130743','2.084')
