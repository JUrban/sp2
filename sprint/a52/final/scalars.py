"""Directed integer check at the 2.0315 height. Sixteen explicit cells for the packet ratio."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"product"))
from scalar import I,pi,log,log2,sq

Y=I("2.136112")
A=(pi*Y).cosh()
c=I(".312429")
T=I(".001219")
t=(-pi*Y).exp()
u=I(".04")
q=Y*Y+I(".25")
D=I("2.0315")
slope=I("1.108977125312")
b=pi*c*slope/(2*A*A)
h=I(".99999")
x=pi*u


def tip():
    assert pi>I("3.14159")
    assert 410<A<I("410.7") and t<T
    r=(Y+t/2)/(1-2*Y*t)
    lower=(1+t*t)*(1/pi-(Y+1/(3*pi))*t*t/3
           +(2*log(1-2*Y*t)-log(1+t*t))/(4*t)+Y)
    assert lower>c and r-1/(4*r)>D
    assert (pi*Y).tanh()>h
    assert Y+(1/sq(A)-log(I(".69")))/(2*pi*h)<I("2.4")
    assert I(".6")/(pi*I(".69")*(2*pi).tanh())<I(".3")
    assert I(".3")*(I(".55")+2*I(".25300"))<I(".32")
    print("Midline ratio and bank constant", (r-1/(4*r)).display(),lower.display())


def packet():
    R=(1+D*D).sqrt()
    assert R<I("2.265") and D/R>I(".897")
    assert R-D<I(".233") and I("1.01")*I(".233")<I(".236")
    assert D>I("2.02") and I("1.2")*I(".233")<(D-1-I(".005"))/2
    assert I("1.23")*I(".99")>D-1+I(".01")
    k=I(".99")*I("1.897")*I("1.23")
    assert k>I("2.309") and k>D+R-2+I(".01")
    assert I("1.23")*I(".2005")<I("1.024")*I(".242")
    print("Lower bound on 4(h-h0)/(1-sigma)", (k-D-R+2-I(".01")).display())


def path():
    # r=x_Y<2.42, and r-1/(4r) has derivative >1 up to height 2.4.
    assert (I("2.4")+T/2)/(1-I("4.8")*T)<I("2.42")
    assert (1-pi*(2*Y*Y+I(".5"))*T)*(1+1/(4*I("2.42")**2))>1
    assert pi*(2*Y*Y+I(".5"))>4*Y
    # q(y)*t(y) and y*t(y) decrease on this interval.
    ratios=[]
    for i in range(16):
        l=Y+i*(I("2.4")-Y)/16
        r=Y+(i+1)*(I("2.4")-Y)/16
        num=1-2*pi*(l*l+I(".25"))*(-pi*l).exp()
        lower=num*(1/sq(1-2*r*(-pi*r).exp())+I(".25")/sq(r+T/2))
        assert lower>I("1.024")
        ratios.append(lower)
    print("Midline derivative lower bound",min(ratios,key=lambda x:x.lo).display())
    assert 1/q-I("6.21")*t<I(".2005")
    assert sq(2*pi*u)<I(".8")
    # Rational angle improves, even remainder costs at most .013 u^2.
    assert I("2.4")**2+I(".54")**2<(1-T*T)/(2*pi*T)
    assert Y/(I("2.4")**2+(I("2.4")**2+u**2)**2)>I(".05")
    assert pi*pi*T*(1+T*T)/(1-T*T)**2<I(".013")
    assert (1+5*T)/(Y*(1-T))<1
    assert 1/q<I(".208")
    assert (I(".208")*u).exp()<I("1.01") and 1/I("1.01")>I(".99")
    # Negative derivative correction and monotone loss.
    assert 2*pi*(1-x*x/2)/(1+T*T)>I("6.21")
    assert 1/(I("2.4")**2+I(".25"))>I("6.21")*T
    assert Y/(I("2.4")**2+I(".25"))**2>I("6.21")*pi*T
    w=I(".208")*u/2
    assert w.sinh()/w<I("1.00001")
    cost=I("1.00001")*(1/q-I("6.21")*t)*((q+u*u)*(1+t*t)).sqrt()/(1-5*t)
    assert cost<I(".4425")
    # Sum all derivative remainders for the curvature.
    assert I("2.4")**2+I(".54")**2<I("2.5")**2
    assert I("4.8")**2+4*u*u<25
    curvature=(2*pi*T+(5*pi**2+4*pi)*5*T*T/(1-5*T)+((5*pi+2)*T/(1-5*T))**2
               +2*pi*pi*T*T/(1-T)**2+2*pi*T**3*(1+3*pi*I("2.5"))/(1-T*T)**2)
    assert curvature<I(".009")
    gamma=I(".0045")+I(".4425")**2/(2*(1-(I(".4425")*u)**2))
    slack=I(".69").sqrt()*(h*h/2-3*x*x/8-I(1)/410**2)
    assert slack>I(".4")
    coeff=(gamma*I("410.7")/c-I(".4")*pi*pi)/sq(pi*h)
    assert 0<coeff<I("13.25")
    print("Modulus and curvature bounds",cost.display(),curvature.display())
    print("Phase credit and net coefficient",slack.display(),coeff.display())


def tilt():
    # Paired-pole derivatives and continuation on the left.
    assert c/A<I(".0012")
    assert (1-(pi*I(".0001"))**2/2)/slope>I(".9")
    assert (pi*I("1.5")).cosh()<I("55.67") and (pi*I(".51")).cosh()<I("2.6")
    w=sq(I("55.67")/410)
    mult=(1+I("1.345")*w)/(sq(1-w)*(1-w).sqrt())
    assert I("55.67")*mult<60 and I("2.6")*mult<3
    e=I("6e-6")
    assert 1/sq(A)<e and I("1.345")**2*e<2
    assert e*(I("1.345")+sq(1+e)+2+e)/(sq(1-e)*(1-e).sqrt())<I(".001")
    z=I(".56")
    assert (pi*I("1.95")).cosh()/A<z
    assert z*(1+z*z).sqrt()/(1-z*z)<1
    assert (1+(slope-1)/2)*c/A<I(".0012")
    assert sq(A/56)-1>49
    alpha=pi*I("14e-6")
    assert alpha/(1-sq(alpha)/2)<I(".00005")<(pi*I("1.5")).tanh()
    print("Complex derivative multiplier",mult.display())


def results():
    assert I("1.36e-6")<b<I("7e-6") and (2/pi)*(1-b)>I(".636615")
    assert I(".46")*I("1.25")>I(".57")
    m0=I(10**12)
    assert 301<m0**2
    cost=(I(".04")-I("1.44")*b.sqrt())*m0*b*b.sqrt()
    assert cost>log(10*m0*m0/(I(".001")*b))>2
    base=(log(2*pi)-1)/(2*log2)
    print("Slope and base exponent",b.display(20),base.display(18))
    floors={10**12:60440184619,2*10**12:60440231270,10**13:60440272990,
            10**14:60440284142,10**15:60440285489,10**16:60440286166,10**20:60440286186}
    for k,j in [(10**12,1301899),(2*10**12,1768418),(10**13,2185608),
                (10**14,2297134),(10**15,2310602),(10**16,2317368),(10**20,2317572)]:
        tau=k*sq(b)
        assert tau>I("4.45")
        eta=I("3.65" if k<10**16 else "2.41")*b.sqrt()+112*b+(I("3.35")+log(tau)/2)/tau
        assert 0<eta<I(".94")
        gain=(1-eta)*b/(2*log2)
        assert j<gain*10**12<j+1
        assert floors[k]<10**11*(base+gain)<floors[k]+1
        if k>=10**14:assert base+gain>I(".6044028")
        if k>=10**16:assert base+gain>I(".60440286")
        print("n",2*k,gain.display(18),(base+gain).display(18))

if __name__=="__main__":
    for f in (tip,packet,path,tilt,results):
        f()
