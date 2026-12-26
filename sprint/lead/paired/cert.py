"""Directed check of the displaced-pole contour for the 2.033 packet."""
from flint import arb as A, ctx
if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.prec=128
pi=A.pi()
profile=[(A(v)/10000,A(x)/10000) for v,x in
         [(0,0),(900,656),(1700,1220),(2200,1555),(2600,1811),
          (3500,2334),(4300,1250),(4900,575),(5500,0)]]
# B, T, d each in units of 1e-7.
terms=[
    (391163,12,798),
    (800104,72779,3798),
    (1196028,279203,7774),
    (1266377,146082,13234),
    (1702099,769809,15725),
    (1481609,533290,19045),
    (1953887,937598,22571),
    (2204404,1140486,24415),
    (2555058,1449117,17043),
    (2834252,1580891,21027),
    (2317710,1380189,6161),
    (3271862,1727255,33261),
    (3845788,1440524,4681),
    (3976821,1162164,7885),
    (4153384,876040,10101),
    (4374866,556962,12006),
    (4658948,271410,10729),
    (5037795,531,4255),
]
poles=[tuple(A(c)/10**7 for c in row) for row in terms]
slope=1+4*sum(d for b,t,d in poles)
Y=A('2.13758')
c=A('.3124486')
a=(pi*Y).cosh()
b=pi*c*slope/(2*a*a)

def profile_checks():
    assert A('1.0936')<slope<A('1.0941')
    for B,T,d in poles:
        assert 0<d and 0<T<B<A('.55')
        assert (1+T*T-B*B)**2+4*T*T*B*B<1
        assert B*B+T*T<A('.345')
        ok=False
        for (u,x),(v,y) in zip(profile,profile[1:]):
            if u<B<v:
                assert T<x+(y-x)*(B-u)/(v-u)
                ok=True
        assert ok
    cells=0
    for (u,y),(v,z) in zip(profile,profile[1:]):
        def verify(l,r,depth=0):
            nonlocal cells
            assert depth<25
            t=l.union(r)
            V=u+t*(v-u)
            X=y+t*(z-y)
            R=X/V if u>0 else A(656)/900
            Q=1+X*X-V*V
            P=2*(1-R*R)-V*V*(1+R*R)**2
            def check():
                if not (Q>A('.69') and P>0 and V*V+X*X<A('.36')):return False
                if not P*(1+P*V*V/2)*Q*A('.99999')>A('1.24')*R:return False
                if not X*V<A('.04')*pi*Q*A('.99999'):return False
                cost=A(0)
                for B,T,d in poles:
                    for L in (V-B,V+B):
                        S=X*X+L*L-T*T
                        D=S*S+4*T*T*L*L
                        if not D>0:return False
                        cost+=d*S/D
                return cost>0 and cost+A('14.9')*X*V*V/(Q*Q)<A('.99999')
            if check():
                cells+=1
                return
            m=(l+r)/2
            verify(l,m,depth+1)
            verify(m,r,depth+1)
        verify(A(0),A(1))
    print("Contour verified",cells,"intervals. Slope factor",slope.str(13))


def bank_checks():
    t=(-pi*Y).exp()
    x=(Y+t/2)/(1-2*Y*t)
    lower=(1+t*t)*(1/pi-(Y+1/(3*pi))*t*t/3
                      -(1+t*t).log()/(4*t)+(1-2*Y*t).log()/(2*t)+Y)
    assert x-1/(4*x)>A('2.033') and lower>c
    assert 412<a<413 and A('1.36e-6')<b<A('7e-6')
    assert (2/pi)*(1-b)>A('.6366')
    assert c/a<A('.0012')
    assert (pi*A('.0001')).cos()/slope>A('.9')
    assert (pi*A('1.5')).cosh()<A('55.67') and (pi*A('.51')).cosh()<A('2.6')
    e=(A('55.67')/412)**2
    mult=(1+A('1.345')*e)/(1-e)**A('2.5')
    assert A('55.67')*mult<60 and A('2.6')*mult<3
    assert (pi*A('1.95')).cosh()/412<A('.56')
    assert (pi*A('14e-6')).tan()<A('.00005')
    assert (A(412)/56)**2-1 > 49
    assert A('.6')/(pi*A('.69')*(2*pi).tanh())<A('.3')
    T=A('.001213');u=A('.04')
    assert t<T and (pi*Y).tanh()>A('.99999')
    assert Y+(1/a**2-A('.69').log())/(2*pi*A('.99999')) < A('2.4')
    assert A('2.4')**2+A('.54')**2<(1-T*T)/(2*pi*T)
    assert 1/(Y*Y+A('.25'))<A('.208')
    assert (A('.208')*u).exp()<A('1.01') and 1/A('1.01')>A('.99')
    assert (pi*u).cos()>T
    assert (1-pi*(2*Y*Y+A('.5'))*T)*(1+1/(4*A('2.42')**2))>1
    assert (A('2.4')+T/2)/(1-A('4.8')*T)<A('2.42')
    assert Y/(A('2.4')**2+(A('2.4')**2+u**2)**2)>A('.05')
    assert pi*pi*T*(1+T*T)/(1-T*T)**2<A('.013')
    assert A('1.48')*A('.208')<A('.31')

    curvature=(2*pi*T+(5*pi**2+4*pi)*5*T*T/(1-5*T)+((5*pi+2)*T/(1-5*T))**2
                +2*pi*pi*T*T/(1-T*T)**2+2*pi*T**3*(1+3*pi*A('2.5'))/(1-T*T)**2)
    assert curvature<A('.009')
    d=A('.208')*u/2
    assert d.sinh()/d<A('1.00001')
    loss=A('1.00001')*((Y*Y+A('.25')+u*u)*(1+T*T)).sqrt()/((1-5*T)*(Y*Y+A('.25')))
    assert loss<A('.46')
    assert A('.0045')+A('.46')**2/(2*(1-(A('.46')*u)**2))<A('.111')
    assert A('.111')*413/(c*(pi*A('.99999'))**2)<A('14.9')
    assert (1+5*T)/(Y*(1-T))<1
    print('Ratio',(x-1/(4*x)).str(14),'slope',b.str(14))

def gains():
    ln2=A(2).log()
    base=((2*pi).log()-1)/(2*ln2)
    for m in [10**12,2*10**12,10**13,10**14,10**15,10**16,10**20]:
        tau=m*b*b
        assert tau>A('4.45')
        eta=A('3.65')*b.sqrt()+112*b+(A('3.35')+tau.log()/2)/tau
        gain=(1-eta)*b/(2*ln2)
        print(2*m,gain.str(14),(base+gain).str(15))

if __name__=="__main__":
    profile_checks()
    bank_checks()
    gains()
