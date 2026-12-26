"""Directed fixed-point check of the adaptive tilt, banks, transfer, and exponent."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"product"))
from scalar import I,pi,log,log2,sq

Y=I("2.135625")
A=(pi*Y).cosh()
c=I(".3124226")
k,l,h=I(".00148"),I(".0002"),I(".000037")
slope=I("1.114528823468")
b=pi*c*slope/(2*A*A)
d1,d3,d5,d7=1+k+2*l+5*h,-k-3*l-9*h,l+5*h,-h
T=I(".00122")


def straight():
    margins=[]
    for i in range(5500,10000):
        x=I(i)/10000
        u=I(i+1)/10000
        t=(1-x*x).sqrt()/(A+(A*A-1+x*x).sqrt())
        y=-log(t)/pi
        cost=c*(1+4*k*u**2+16*l*u**4+64*h*u**6)
        bound=(1+t**2)*(1/pi-(y+1/(3*pi))*t**2/3-log(1+t**2)/(4*t)+log(1-2*y*t)/(2*t)+y)
        assert y>Y and T>t>0 and bound>cost
        margins.append(bound-cost)
    j=min(range(len(margins)),key=lambda i:margins[i].lo)
    print("Straight margin at",(5500+j),margins[j].display(18))


def contour():
    assert I("3.14159")<pi<I(22)/7
    assert 409<A<I(410) and (-pi*Y).exp()<T
    assert I(".55")+2*I(".25749676")<I("1.066")
    assert I(".3")*I("1.066")<I(".32")
    assert I(".2405")-2*I(".165")*I(".04")>0
    assert I(".037")*(1+I("2.031")**2)>I(".18")>I("1.0258")*I(".165")
    assert I("1.0258")*I(".2405")>I("1.23")*I(".2004")
    assert I("2.4")**2+I(".54")**2<I("2.5")**2
    tail=6*T**5/(5*(1-T**2))
    assert tail<I("4e-15")
    print("Tail bound",tail.display(26))


def derivatives():
    assert d1>I(1) and d3<0<d5 and d7<0
    assert 3*d3+5*d5<0
    low=d1+3*d3-5*d5+7*d7
    assert low>I(".99")*d1
    assert 1+4*k+16*l+64*h<I("1.125")
    assert I("1.125")*c/A<I(".0012")
    assert d1-d3+d5-d7+(slope-d1)/2<I("1.125")
    assert (pi*I("1.95")).cosh()/A<I(".56")
    assert I(".56")*(1+sq(I(".56"))).sqrt()<1-sq(I(".56"))
    assert 1/sq(A)<I(".000006")
    e=I(".000006")
    assert I("1.345")**2*e<2
    difference=e*(I("1.345")+sq(1+e)+2+e)/(sq(1-e)*(1-e).sqrt())
    assert difference<I(".001")
    assert (1-(pi*I(".0001"))**2/2)*I(".99")>I(".9")
    # Negative v^2 coefficient gives the real polynomial derivative upper bound.
    # Absolute values suffice for its complex derivative.
    e=sq(I("55.67")/409)
    delta=(-3*d3*e+5*d5*e**2-7*d7*e**3)/d1
    assert delta<I(".0002")
    mult=(1+I("1.345")*e)/(sq(1-e)*(1-e).sqrt())*(1+delta)
    assert I("55.67")*mult<60 and I("2.6")*mult<3
    print("Lower ratio of polynomial derivatives", (low/d1).display())
    print("Rational perturbation, polynomial complex correction", difference.display(),delta.display())
    print("Derivative bounds", (I("55.67")*mult).display(),(I("2.6")*mult).display())


def transfer():
    assert I("3.1e-6")<b<I("3.3e-6")
    assert 2/pi*(1-b)>I(".636615")
    assert I(".46")*I("1.01")>I(".46")
    m0=I(10**12)
    cost=(I(".04")-I("1.44")*b.sqrt())*m0*b*b.sqrt()
    assert cost>log(10*m0*m0/(I(".001")*b))>2
    base=(log(2*pi)-1)/(2*log2)
    print("Slope and base exponent",b.display(20),base.display(18))
    floors={10**12:60440187107,2*10**12:60440233475,10**13:60440274931,
            10**14:60440286011,10**15:60440287348,10**16:60440288132,10**20:60440288152}
    for m,floor in floors.items():
        tau=m*sq(b)
        assert tau>I("4.45")
        eta=I("3.65" if m<10**16 else "2.17")*b.sqrt()+112*b+(I("3.35")+log(tau)/2)/tau
        assert 0<eta<I(".94")
        gain=(1-eta)*b/(2*log2)
        assert floor<10**11*(base+gain)<floor+1
        print("n",2*m,gain.display(18),(base+gain).display(18))


if __name__=="__main__":
    for f in (contour,derivatives,transfer,straight):
        f()
