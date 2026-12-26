"""Independent Arb bounds on the a52/lower wide contour, envelope and table."""
from flint import arb as Q, ctx
from math import isqrt
ctx.prec = 200
if not __debug__: raise RuntimeError("Enable assertions")
pi = Q.pi()
T,p = pi/2,2/pi
m = Q(5*10**10)
l,b = Q("2.26742e-6"),Q("2.46902e-6")
a,d = 3*l,34*b
ks = Q(".008")
K = Q(".88")
v0 = Q(".0021")
tau = Q(284)

def detours():
    f = 1+4*sum(map(Q,(".000111",".000961",".01618",".000767")))
    assert f.contains(Q("1.072076"))
    for yy,cc,r in (("2.17363",".3129091","2.070"),("2.18727",".3130743","2.084")):
        y,c = Q(yy),Q(cc)
        u = (-pi*y).exp()
        x = (y+u/2)/(1-2*y*u)
        assert x-1/(4*x)>Q(r)
        assert (1+u*u)*(1/pi+y-(y+1/(3*pi))*u*u/3+
             (2*(1-2*y*u).log()-(1+u*u).log())/(4*u))>c
        B = f*pi*c/2/(pi*y).cosh()**2
        assert l<B<b
        print("Displacement slope",B.str(14))
        yield B

def gains():
    L,R = detours()
    assert tau/a**2<Q("6.2e12")
    assert Q("1.91")+tau.log()/2>d*((2*pi*Q("6.2e12")).log()-1)/2
    assert (2*pi*m).log()/(4*m*Q(2).log())>Q("1.909e-10")
    for mult,i,A,j,C in [
        (1,254532,33,110207,34), (2,755082,25,613074,28),
        (4,1088830,20,946503,21), (10,1365972,14,1223248,15),
        (20,1496398,11,1353501,12), (40,1583286,9,1440431,9),
        (100,1656104,6,1512981,7), (200,1690768,5,1547054,5)]:
        M = mult*m
        out=[]
        for B,s,h in [(L,A,i),(R,C,j)]:
            assert 3<=s<=34
            t = M*(s*B)**2
            assert t>tau
            g = 1-ks-s*(s*B).sqrt()-((Q("2.4")*s**3+16)*B+
                    (Q("2.41")+t.log()/2)/(M*B**2))/(s-1)
            assert 0<g<1-ks
            G = ((2*pi*M).log()/M-2*(1-g*B).log())/(4*Q(2).log())
            assert h<10**12*G<h+1
            out.append((10**6*G).str(13))
        print("n =",mult*10**11,*out)

def derivatives():
    assert d<Q(".000084") and p*(1-b)>Q(".6366")
    assert (pi*d).tan()<Q(".001")<(pi*Q("1.5")).tanh()
    assert (pi*Q("1.95")).cosh()*2<(pi*Q("2.17363")).cosh()
    assert 6/Q(".48")**2<32
    assert ks+34*d.sqrt()<Q(".32")
    assert ks+4*K**2*34*d*d.sqrt()<Q(".01")
    assert 16*K**2*34*d*d.sqrt()<1
    assert 2*d/K<Q(".0002")
    assert 6*d.sqrt()/K**2<Q(".072")
    # Descent, tails and curvature.
    assert p-38*d>Q(".5")
    assert (1/(1+Q(".01")**2)-164*d)/2>Q(".31")*(1+d)
    assert (Q(".5")-164*d)/2>Q(".011")*(1+d)
    assert Q(2).log()/2-26*d>Q(".011")*(1+d)
    assert 327*b<Q(".003")
    perturb = Q(".0012")+b+Q("2.02")*b*6
    assert perturb<Q(".0013")<Q(".13")*Q(".0105")
    assert perturb+(1+d)/2000<Q(".0048")
    assert 1+d<Q("1.0001") and Q("2.2")/(1+Q("2.2")**2)-8*d>Q(".35")
    assert b*d+ks*b*(1+d)+K*d**2<Q("1e-6")
    assert 1+44*Q("1.01")**2*b<Q("1.01")
    assert 1-Q(".32")-50*b>Q(".65")
    assert 88*Q("1.01")**3/6<16
    assert Q(".0002")+(6+38*Q("2.02"))*b<(Q("2.5")-T*T)/2
    assert 1+88*d+6*b+Q(".0002")+38*Q("2.02")*b<Q("2.5")
    assert Q(".7")*T*T+87*b/v0<Q("2.5") and 87*b/Q(".02")+T*T<Q("2.5")
    assert 88+300*p+500*b+Q(".072")<280
    assert 18+38*p+120*b+Q(".0002")<62
    assert 7+8+Q(".0012")/Q(".05")+Q(".32")*b<16

def displaced():
    assert pi.tanh()/2-8*d>Q(".48") and pi.tanh()-5*d>Q(".98")
    assert 88+626+3*17*80+2*17**3<15000
    y = Q(".025")
    for s in (3,34):
        upper=Q(".5")+2500*s*b+1/Q(s)-K+K**3*s*b/y**2
        print("Large height cost slack",s,(-upper).str(11))
        assert upper<0
    z = Q(".8")
    assert 1/z+pi*(1+z)/(pi*z).sin()<11
    assert (1+z)/z*(T*z).sinh()/(T*z).cos()<12
    D4,Z4 = 7*pi**4/60,16*T**5/5
    assert d*d+y*y<Q(".0251")**2
    for h in (Q(".0251"),Q(".05")):
        r = z-h-Q(".001")
        D5,Z5 = 264/r**4,1440/r**5
        D3 = pi**2/3+D4*h+D5*h*h/2
        Z3 = 2*T**3+Z4*h+Z5*h*h/2
        Z2 = 2*T**3/3+Z3*h
        assert Z2<Q("3.5")
        if h<Q(".03"):
            assert D3<4 and Z4+h*Z5<166
            assert Z3<Q("10.3")<4*T**3 and Z2<Q("2.85")
            assert T+Z2*h<Q("1.65") and T-Q("1.65")*h>Q("1.5")
    assert 4+3*Q("1.65")*Q("2.85")/Q("1.5")**2<6*Q("1.8")
    s,c = Q("1.15"),Q(".83")
    assert Q(".5")+Q("1.8")*d+16*(d*d+y*y)/3<K*s/(K*K+s)
    assert 2*T**3/3+Q("10.3")*d+83*s*d<c*pi and s*c<1
    assert (c+16*b+c**2*K**2/2)**2/(2*c*c)<K
    assert Q("2.3")+16*b<Q("2.4")

def banks():
    assert v0<Q("1.4")*l.sqrt() and Q("1.4")*b.sqrt()<Q(".01")
    assert Q(".55")*Q("1.4")**2+Q("1.01")/(T-38*Q("1.4")*b.sqrt())<Q("1.76")
    assert p-Q("1.76")*b>1/Q("1.58") and Q("1.76")*b<Q(".5")*Q(".01")**2
    assert 2*Q("1.58")*(2*Q("1.76")**3).sqrt()/3<Q("3.49")
    assert ks>Q("4.99")*b.sqrt() and Q(".46")*ks>Q("1.5")*b.sqrt()
    assert m*l*l.sqrt()*(Q("1.5")-34*b.sqrt())>(10000*m*m/a).log()
    assert 2*(d*d).exp()<Q("2.001")

def kernel():
    assert (T-Q("3.5")*Q(".05")-Q(".015"))/2-327*b>Q(".65")
    assert 2*T*T/3+300*Q("2.02")*b+24*b+Q(".072")<Q("1.75")
    assert (pi/Q(".3")).sqrt()/Q(".6")<6
    r = (m*v0).sqrt()
    for v,g in [(v0,Q(".65")),(Q(".05"),Q(".3"))]:
        J=(Q("1.75")+2500*(v*v+Q("1e-6")).sqrt())/(m*v**3).sqrt()+303/m.sqrt()
        err=7/r+6/r**2+J/(6*g*g)
        assert err<Q(".15")
        print("Cubic cost",err.str(12))
    r1 = (m*Q(".999")).sqrt()
    assert 7/r1+6/r1**2+280*m/r1**3/Q(".54")<Q(".003")
    assert Q(".298")*Q("1e-6")*r*r>(4*r*10**5).log()
    assert Q(".2")*m>(10**7*m.sqrt()/a**2).log()
    assert 1-5*10**6/r**2>Q(".95")
    assert 1-5/(Q(".999")*(2-Q("1.01")/3)**2*tau)>Q(".993")
    assert (1+88*Q(".001")+6*b+Q(".0002")+38*Q("2.02")*b)/(2*Q(".999"))<Q(".55")
    assert Q(".95")*(pi/Q("1.25")).sqrt()-Q(".151")>2*pi*Q(".20")
    assert Q(".993")*(pi/Q(".55")).sqrt()-Q(".004")>2*pi*Q(".37")

def reconstruction():
    assert 1-88*Q(".001")-6*b-Q(".0002")>Q(".9")
    assert (1/(Q("1.8")*tau)).exp()<Q("1.003")
    assert Q(".45")*Q("1e-6")*m>(1000/a**2).log()
    delta = Q(".5")/m.sqrt()
    assert Q(".5")/tau.sqrt()<Q(".03") and Q(".75")+delta<1-Q(".24")
    assert (2*delta+delta**2).exp()/(1-Q(".03")/(2-Q("1.01")/3))**2<Q("1.04")
    assert Q("2.5")*(1+d)+280*(Q(".001")+delta)<3
    assert 140*delta+31*delta**2*10**6<Q(".002")*Q(".24")
    assert 16*delta<Q(".0002")*Q(".24")
    shifted=Q("1.04")*Q(".375").exp()*(1+d).sqrt()*(pi/Q(".298")).sqrt().asinh()/pi
    print("Shift coefficient",shifted.str(12))
    assert shifted<Q(".92")
    assert (1+d).sqrt()<Q("1.001")
    assert Q("1.003")*(Q(".93")+Q("1.001"))/Q(".37")<Q("5.25")
    assert (Q("1.003")*Q(".93")+Q(".001")*Q("1.001"))/Q(".20")<Q("5.25")
    assert Q("1.003")*Q("2.002")*3/2<Q("3.02")
    assert Q("3.02")/tau.sqrt()+Q("5.25")*Q("2.002")<11
    assert 11*Q("-2.41").exp()<Q(".99") and Q(".81")**25+Q(".99")<1

def sine():
    # Keep weights exact until accumulation. Use nearest candidates
    # (3+4k)/2 to each interval by direct enumeration.
    def grid(M,N):
        D = 2*M*N**3
        U = 10**17
        def phase(j):
            return max(0,3*j*N**2-j**3)
        rows=[]
        for j in range(1,isqrt(3*N*N)+2):
            lo,hi = sorted([phase(j-1),phase(j)])
            num,den = (2*j,3*N*N-j*j) if j<=N else (1,j-1)
            rows.append((lo,hi,num,den))
        best=0
        for i in range(M,8*M):
            total = (123*U*M+1000*i-1)//(1000*i)
            for lo,hi,num,den in rows:
                a,b = 2*i*lo,2*(i+1)*hi
                dist = min(max(a-k*D,k*D-b,0) for k in (-1,3,7,11,15,19))
                trap = max(0,D**2-dist**2)
                total += (num*U*trap+den*D**2-1)//(den*D**2)
            best=max(best,total)
        print("Sine grid",M,N,best)
        return Q(best)/U
    C = 3/(2*pi)-1/(3*pi*pi)
    w=Q("1.15")
    assert pi/3<Q("1.16")
    assert 2/(3*Q(3).sqrt()*pi)<Q(".123")
    assert C+Q("1.5").log()+w.log()+4/(24*pi*w*(w*w-1))<Q("1.14")
    assert grid(100,200)<Q(".714243435466")
    assert C+Q(".714243435466")<Q("1.16")

def saddle():
    sigma=Q(".000272")
    assert m*sigma**3>1
    assert Q(".31")-19*sigma>Q(".3")
    assert Q(".01")/(T/100).tanh()-p>Q("1e-5")>2*sigma**2
    assert (T*T+38*sigma)/2<Q("1.24")
    v=Q(".001")
    r=Q(".4")
    fifth=24*7/r**4+120*3*p/r**5
    assert fifth<29000 and 7*pi**4/60+16*p*T**5/5+v*fifth<100
    assert 2*T*T/3-100*v-300*v*v-38*v>Q("1.5")
    assert (2*T*T/3+100*v+300*v*v)/6<Q(".30")
    assert T/Q("2.97")<Q(".55") and Q(".55")*T<Q(".87")
    assert (T-38*v-Q(".015"))/2-19*sigma>Q(".7")
    assert (Q("1.65")+2800*v)/(6*(m*v**3).sqrt())<Q(".106")
    assert 1-Q(".87")**2/(4*Q(".75"))-15*Q(".3")**2/(16*Q(".75")**3)>Q(".54")
    assert 1-15*Q(".106")**2/(16*Q(".3")**3)>Q(".54")
    for g,h,four in [(Q(".7"),sigma,sigma),(Q(".3"),1/(m*v).sqrt(),1/(m*v*v))]:
        assert 2*h/g+(pi/g).sqrt()*(h*h/(2*g)+315*four/(4*g**2))<Q(".10")
    r = Q(".01")/sigma
    assert Q(".3")*r*r>(1000*(pi*m).sqrt()).log()
    assert Q(".3")*r*r>(1000/(Q(".3")*r)).log()
    assert Q(".54")*(pi/Q("1.24")).sqrt()-Q(".102")>2*pi*Q(".1")

def dilation():
    sm,e=m.sqrt(),Q(1).exp()
    L,Y=Q(24),2/sm.sqrt()
    assert L/sm<Y<Q(".005")
    assert 2*e*m/((m-1)/12)**2+4/(m/8)<1
    assert (2*pi).sqrt()+25/sm<3
    assert 2*(pi/2).sqrt()/(L*(L**2/2)**2)<Q(".0001")
    assert (1-2/sm)**(-2)<Q("1.01")
    assert 2*T**5/15+7*pi**4/1800+192*(T+1)*Y**2/(1-4*Y**2)<2
    costs = [Q(".0001"),(29*L+Q("2.4")*L**3/3)/sm+L*L/m,Q("4.04")/L,
             6000/sm+2/(m*(Q(2).log()-Q(".5"))),6*(1+2/m)/(m*Y**3).sqrt(),
             (1+2/m)*(Y**2/2+2*Y+2*m*Y**5/5)]
    for x,y in zip(costs[1:],(".052571",".168334",".026833",".097552",".035537")):
        assert x<Q(y)
    assert sum(costs)<Q(".382")
    assert (pi/2-Q(".382")-Q("1.16")*(1+2/m))*e/pi>Q(".024")
    assert T/2-1-(T/2).log()>Q(".02")
    assert 2*e*m/(Q(".02")*(m-1))**2<Q(".001")
    assert 4*Q(2).log()/Q(".023")<121
    assert 10*sm*(4+121*m)+121*m<m*m

if __name__=="__main__":
    for f in (gains,derivatives,displaced,banks,kernel,reconstruction,sine,saddle,dilation):
        f()
        print(f.__name__,"PASS")
