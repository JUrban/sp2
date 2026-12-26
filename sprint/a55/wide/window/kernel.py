"""Uniform constants on low-energy kernels, poles, high energies and boundary costs."""
from flint import arb as Q,ctx
ctx.prec=168
if not __debug__: raise RuntimeError("Enable assertions")
pi=Q.pi()
T,p=pi/2,2/pi
chi=T*T/3
eps,lam,r=Q(".002"),Q(".019"),Q(".5")
l,b=Q("2.26742e-6"),Q("3.2e-6")
lo,hi=l.sqrt(),b.sqrt()
m=Q("2.25e9")
A,B=Q(".24"),Q("1.54")
v0=Q(".0021")

def tilt():
    assert chi*B**2/2<1
    assert eps>Q("1.01")*hi
    assert 8*hi*Q("3.5")<p
    assert lam+1+hi**2*B**2/2<Q("1.02")
    assert Q("1.01")-44*Q("1.01")**2*b>1
    assert 1-lam-Q(".5")-6*b-Q(".4")-44*b>0
    assert Q(".001")+hi/(4*Q(".49"))<Q(".002")
    assert 1-88*Q(".001")-6*b>Q(".9")
    assert 2*Q("1.02")*19*2+250<328
    assert Q(".31")-328*b>Q(".3") and Q(".011")-328*b>Q(".008")
    assert Q(".0012")+b+Q("2.04")*b*6<Q(".0013")
    assert b*Q("1.01")*b+lam*b+hi**3<Q("1e-6")
    assert 7+8+Q(".0012")/Q(".05")+(lam+Q(".5"))*b<16
    assert 2*B**2*hi**4<b
    assert 7+38*Q("2.04")<87
    assert (6+38*Q("2.04"))*b+hi*chi*B/2<(Q("2.5")-T*T)/2
    assert T*T+87*b/Q(".02")<Q("2.5")
    assert Q(".7")*T*T+87*b/v0<Q("2.5")
    assert (1+2*Q(".001")+6*b+hi*chi*B/2+38*Q("2.04")*b)/(2*Q(".999"))<Q(".503")
    assert (T-Q("3.5")*Q(".05")-Q(".015"))/2-328*b>Q(".65")
    # Through height .001 along real saddles.
    assert 88+300*p+24*b+2*chi<282
    assert 3*(B*hi)**2*hi**2/(4*Q(".95")**4)<Q(".001")
    assert 2*T*T/3+300*Q("2.04")*b+24*b+Q(".001")<Q("1.67")
    R=Q(".74")
    assert Q(".051")+R<Q(".8")
    assert 7*pi**4/60+16*p*T**5/5+Q(".051")*(264/R**4+1440*p/R**5)<300

def window():
    assert Q(".75").sqrt()>Q(".866")
    assert hi*(r+1+eps/A)+1/A<(1+r)/Q(".05").sqrt()
    assert (1+2*B**2*b)**2<Q("1.01")
    assert (1+r)**2/(r+Q(".866"))**2<Q("1.21")
    assert Q("1.21")*(Q("2.01")*hi*B+2/(r+Q(".866")))<Q("1.8")
    assert Q("1.01")*(Q("2.01")+4)<7
    assert 2/(l*A**2)<Q(".45")*m
    assert (2*eps**2/A**2).exp()<Q("1.001")
    assert Q(".45")*m*Q(".0005")**2>(20000/l).log()
    assert Q("1.01")*hi<A

def right():
    assert Q("1.4")*lo>v0
    assert Q("1.4")*hi<Q(".01")
    assert Q(".55")*Q("1.4")**2+Q("1.02")/(T-Q("3.5")*Q("1.4")*hi)<Q("1.76")
    assert p-Q("1.76")*b>1/Q("1.58")
    assert Q("1.76")*b<Q(".5")*Q(".01")**2
    assert 2*Q("1.58")*(2*Q("1.76")**3).sqrt()/3<Q("3.49")
    assert (1+r)**2*B**2*hi**2/Q(".46")**2<Q(".001")
    assert p*(1-b)>Q(".6366")

def kernels():
    assert abs(2-pi*pi/3)+657*Q(".002")<3
    assert abs(2-pi*pi/3)+657*Q(".001")<2
    assert 3+300*Q(".002")+24*b+2*chi<6
    assert Q(".001")/p+Q("2.04")*b<Q(".002")
    assert (1-2*Q(".001")-6*b-38*Q(".002"))/(2*Q("1.001"))>Q(".45")
    # Use Z''(s) <=2 for |s|<=.001 from its value at zero and the global third derivative.
    assert abs(2*p-2*T/3)+300*Q(".001")<2
    assert (1-2*Q(".001")-6*b-2*Q(".002"))/(2*Q("1.001"))>Q(".49")
    assert Q(".49")-6*Q(".001")/(6*Q(".999"))>Q(".48")
    for v,U,g in [(Q(".999"),Q("1.8")*m.sqrt()/125,Q(".48")),
                  (Q(".5"),Q("1.8")*m.sqrt()/125,Q(".3")),
                  (Q(".05"),Q(7),Q(".3")),
                  (v0,Q(7),Q(".65"))]:
        q=(m*v).sqrt()
        J=282/(m*v**3).sqrt()
        if v>Q(".9"):J=6/(m*v**3).sqrt()
        if v<Q(".01"):
            J=(Q("1.67")+300*(v*v+Q("1e-6")).sqrt())/(m*v**3).sqrt()+300/m.sqrt()
        scale=Q("1.01") if v<Q(".01") else Q(9)
        R=min(Q(".001")*m.sqrt(),Q("62.5"))*v.sqrt()
        g_tail=Q(".3") if v>Q(".9") else g
        tail=(scale+1)*(-g_tail*R**2).exp()/(g_tail*R)
        tail+=scale*(-Q(".008")*Q("1e-4")*q**2).exp()/(Q(".008")*Q(".01")*q)
        assert Q(".0005")*q**2>(18*q*10**6).log()
        assert Q(".2")*m>(20000*m.sqrt()/l*10**6).log()
        assert R>1
        tail+=Q("2e-6")
        diff=U/(q*g)+J/(6*g*g)+tail
        err=((pi/g).sqrt()*(U/q+J/(12*g))+tail)/(2*pi)
        print("v",v.str(5),"Taylor integral",diff.str(9),"pole error",err.str(9))
        if v>Q(".9"):
            assert diff<Q(".031") and err<Q(".007")
        assert diff<Q("1.01") and err<Q(".2")
    assert (pi/Q(".503")).sqrt()-Q(".031")>2*pi*Q(".392")
    assert (pi/Q("1.25")).sqrt()-Q("1.01")>2*pi*Q(".08")
    assert Q("1.001")*Q("1.007")*(1+Q("1.01")*b).sqrt()/Q(".392")<Q("2.58")
    assert Q(".001")*Q("1.70")/Q(".08")<Q("2.58")
    assert ((pi/Q(".3")).sqrt()+Q("1.01"))*Q("1.001")/(pi*Q(".001")*m.sqrt()*Q(".08"))<Q("2.58")
    assert Q("1.001")/Q(".995")<Q("1.01")
    assert Q(".81")**25+Q(".99")<1

if __name__=="__main__":
    for f in (tilt,window,right,kernels):
        f()
        print(f.__name__,"PASS")
