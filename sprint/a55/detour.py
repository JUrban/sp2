"""Independent integer interval check for the four-pair detour at 96f6341."""
from crossing import I, M, eta, tau, l, h, pi, ln2, rho, log, right
from bank import Interval

profile = [(I(v)/1000, I(x)/1000) for v,x in
           [(0,0),(150,108),(240,168),(290,194),(370,121),(450,63),(550,0)]]
poles = [tuple(map(I,row)) for row in [
    (".042",".000111",".024"),(".0985",".000961",".057"),
    (".2481",".01618",".14"),(".4699",".000767",".042")]]
slope = 1+4*sum(d for b,d,r in poles)


def cover():
    def segment(v0,x0,v1,x1,first,depth):
        v = Interval(v0.lo,v1.hi)
        x = Interval(min(x0.lo,x1.lo),max(x0.hi,x1.hi))
        r = I(".72") if first else x/v
        q = 1+x*x-v*v
        p = 2*(1-r*r)-v*v*(1+r*r)**2
        ok = q > I(".69") and p > 0 and p*(1+p*v*v/2)*q*I(".99999")>4*I(".31")*r
        ok = ok and x*v < I(".04")*pi*q*I(".99999")
        if ok:
            cost = I("16.8")*x*v*v/(q*q)
            for B,d,R in poles:
                dist = x*x+(v-B)**2
                if not dist>R*R:
                    ok = False
                    break
                cost += d*(1/dist+1/(x*x+(v+B)**2))
            if ok and cost<I(".99999"):
                return 1
        assert depth < 22
        w,y=(v0+v1)/2,(x0+x1)/2
        return segment(v0,x0,w,y,first,depth+1)+segment(w,y,v1,x1,first,depth+1)

    n = 0
    for i, ((v0,x0),(v1,x1)) in enumerate(zip(profile,profile[1:])):
        n += segment(v0,x0,v1,x1,i==0,0)
    print("Independent detour cover",n)


def margins():
    y = I("2.1736")
    u = I(".04")
    t = I(".0011")
    assert (-pi*y).exp()<t
    assert (pi*y).tanh() > I(".99999")
    assert I("2.18727")+(I(1)/461**2-I(".69").log())/(2*pi*I(".99999")) < I("2.4")
    assert (I(461)/56)**2-1 > 64
    a = 2*pi*h
    assert a/(1-a*a/2) < I(".00005") < (pi*I("1.5")).tanh()
    assert I(".314")/461*(1+2*sum(d/r for b,d,r in poles))<I(".0012")
    for B,d,r in poles:
        assert I(".55")-B>r
    v = (I(56)/461)**2
    mult = (1+I("1.25")*v)/((1-v)**2*(1-v).sqrt())
    assert 56*mult<60 and I("2.6")*mult<3
    assert (1-(pi*I(".0001"))**2/2)/slope>I(".9")
    assert I(".6")/(pi*I(".69"))*(I(2)*pi).cosh()/(I(2)*pi).sinh()<I(".3")

    assert I("2.4")**2+I(".54")**2 < (1-t*t)/(2*pi*t)
    assert 1/(y*y+I(".25"))<I(".202")
    assert (I(".202")*u).exp()<I("1.01") and 1/I("1.01")>I(".99")
    assert 1-(pi*u)**2/2>t*t
    assert (1-pi*(2*y*y+I(".5"))*t)*(1+1/(4*I("2.42")**2))>1
    assert (I("2.4")+t/2)/(1-I("4.8")*t)<I("2.42")
    assert y/(I("2.4")**2+(I("2.4")**2+u**2)**2)>I(".05")
    assert pi*pi*t*(1+t*t)/(1-t*t)**2<I(".012")
    assert I("1.53")*I(".202")<I(".31")
    assert I("2.07")/(1+I("2.07")**2).sqrt()>I(".9")
    assert (1+I("2.105")**2).sqrt()<I("2.331")
    assert 2*I(".99")*I(".9")*I("1.53")>2*I("1.331")+I(".01")
    assert I(".23")+I("2.07")>(1+I("2.07")**2).sqrt()
    assert I(".553")/(I("1.998")*I(".25"))<I("1.2")
    assert I("1.2")*I(".23")<(I("2.070")-1-I(".005"))/2
    curvature = (2*pi*t+(5*pi**2+4*pi)*5*t*t/(1-5*t)+((5*pi+2)*t/(1-5*t))**2
                 +2*pi*pi*t*t/(1-t)**2+2*pi*t**3*(1+3*pi*I("2.5"))/(1-t*t)**2)
    assert curvature<I(".008")
    d = I(".202")*u/2
    assert d.sinh()/d<I("1.00001")
    loss = I("1.00001")*((y*y+I(".25")+u*u)*(1+t*t)).sqrt()/((1-5*t)*(y*y+I(".25")))
    assert loss<I(".451")
    assert I(".004")+I(".451")**2/(2*(1-(I(".451")*u)**2))<I(".106")
    assert I(".106")*483/(I(".312")*(pi*I(".99999"))**2)<I("16.8")
    assert (1+5*t)/(y*(1-t))<1
    assert I(".46")*I("1.25")>I(".57")
    assert right*(I(".04")-I("1.44")*rho)>log(10*M*M/(I(".001")*l))
    print("Curvature and modulus limits",curvature.display(),loss.display())


def apply(y,c,D):
    y,c,D=map(I,(y,c,D))
    a = (pi*y).cosh()
    t = (-pi*y).exp()
    assert 461<a<483 and I(".312")<c<I(".314")
    lower = (1+t*t)*(1/pi-(y+1/(3*pi))*t*t/3
                      -(1+t*t).log()/(4*t)+(1-2*y*t).log()/(2*t)+y)
    x = (y+t/2)/(1-2*y*t)
    assert lower>c and x-1/(4*x)>D
    b = pi*c*slope/(2*a*a)
    assert l<b<h and M*b*b>tau
    print("D",D.display(3),"b",b.display(17))
    for m in (10**12,2*10**12,10**13,10**14,10**15,10**16,10**20):
        gain = (1-eta(b,m))*b/(2*ln2)
        print("m",m,"gain",gain.display(18))


if __name__=="__main__":
    cover()
    margins()
    apply("2.17363",".3129091","2.070")
    apply("2.18727",".3130743","2.084")
