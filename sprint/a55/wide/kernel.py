"""Uniform constants on low-energy kernels, poles, high energies and boundary costs."""
from shape import Q,pi,T,p,chi,eps,lam,r,l,b,lo,hi
m=Q("3.9e9")
A,B=Q("1.42"),Q("1.54")
v0=Q(".0021")

def tilt():
    assert chi*B**2/2<1
    assert eps>Q("1.01")*hi
    assert 8*hi*Q("3.4")<p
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
    assert (6+38*Q("2.04"))*b+hi/A<(Q("2.5")-T*T)/2
    assert T*T+87*b/Q(".02")<Q("2.5")
    assert Q(".7")*T*T+87*b/v0<Q("2.5")
    assert (1+88*Q(".001")+6*b+hi/A+38*Q("2.04")*b)/(2*Q(".999"))<Q(".55")
    assert (T-Q("3.5")*Q(".05")-Q(".015"))/2-328*b>Q(".65")
    # Through height .001 along real saddles.
    Y = Q(".001")/lo
    assert 2*Y*Y<A*A
    assert 88+300*p+24*b+3/(A*A-Y*Y)<282
    assert 3*(B*hi)**2*hi**2/(4*Q(".95")**4)<Q(".001")
    assert 2*T*T/3+300*Q("2.04")*b+24*b+Q(".001")<Q("1.67")
    R=Q(".74")
    assert Q(".051")+R<Q(".8")
    assert 7*pi**4/60+16*p*T**5/5+Q(".051")*(264/R**4+1440*p/R**5)<300

def window():
    Y = Q(".001")/lo
    assert (1-Y**2/A**2).sqrt()>Q(".88")
    assert hi*(r+1+eps/A)+1/A<1+r
    assert (1+2*B**2*b)**2<Q("1.01")
    assert (1+r)**2/(r+Q(".88"))**2<Q("1.19")
    assert Q("1.19")*(Q("2.01")*hi+2/((r+Q(".88"))*A))<Q("1.5")
    assert Q("1.01")*(Q("2.01")+4)<7
    assert 2/(l*A**2)<Q(".45")*m
    assert (2*eps**2/A**2).exp()<Q("1.001")
    assert Q(".45")*m*Q(".0005")**2>(1000/l).log()
    assert Q("1.01")*hi+Q("1.4")<3
    assert Q(".198")*m*lo**3>Q(".5")

def right():
    assert Q("1.4")*lo>v0
    assert Q("1.4")*hi<Q(".01")
    assert Q(".55")*Q("1.4")**2+Q("1.02")/(T-Q("3.5")*Q("1.4")*hi)<Q("1.76")
    assert p-Q("1.76")*b>1/Q("1.58")
    assert Q("1.76")*b<Q(".5")*Q(".01")**2
    assert 2*Q("1.58")*(2*Q("1.76")**3).sqrt()/3<Q("3.49")
    # Rates in units b. Minimum over the allowed b.
    z=Q(".46")*lam
    assert lam-Q("3.49")*hi>z
    cost=m*l*(z-Q(".002")*hi)
    print("Other boundary log budget",cost.str(10),(10*m**2*10**6/lo).log().str(10))
    assert cost>(10*m**2*10**6/lo).log()
    assert 1/(Q("1.4")*lo)>4
    assert (1+r)**2*B**2*hi**2/Q(".46")**2<Q(".001")
    assert p*(1-b)>Q(".6366")

def kernels():
    for v,U,g in [(Q(".999"),Q("1.5")/lo,Q(".3")),
                  (Q(".5"),Q("1.5")/lo,Q(".3")),
                  (Q(".05"),Q(7),Q(".3")),
                  (v0,Q(7),Q(".65"))]:
        q=(m*v).sqrt()
        J=282/(m*v**3).sqrt()
        if v<Q(".01"):
            J=(Q("1.67")+300*(v*v+Q("1e-6")).sqrt())/(m*v**3).sqrt()+300/m.sqrt()
        scale=Q("1.01") if v<Q(".01") else Q(9)
        tail=(scale+1)*(-g*Q("1e-6")*q**2).exp()/(g*Q(".001")*q)
        tail+=scale*(-Q(".008")*Q("1e-4")*q**2).exp()/(Q(".008")*Q(".01")*q)
        assert Q(".0005")*q**2>(18*q*10**6).log()
        assert Q(".2")*m>(1000*m.sqrt()/l*10**6).log()
        assert Q(".001")*q>1
        tail+=Q("2e-6")
        diff=U/(q*g)+J/(6*g*g)+tail
        err=((pi/g).sqrt()*(U/q+J/(12*g))+tail)/(2*pi)
        print("v",v.str(5),"Taylor integral",diff.str(9),"pole error",err.str(9))
        if v>Q(".9"):
            assert diff<Q(".07") and err<Q(".012")
        assert diff<Q(".80") and err<Q(".2")
    assert (pi/Q(".55")).sqrt()-Q(".07")>2*pi*Q(".365")
    assert (pi/Q("1.25")).sqrt()-Q(".80")>2*pi*Q(".12")
    assert Q("1.001")*Q("1.012")*(1+Q("1.01")*b).sqrt()/Q(".365")<Q("2.8")
    assert Q(".001")*Q("1.70")/Q(".12")<Q("2.8")
    assert ((pi/Q(".3")).sqrt()+Q(".80"))*Q("1.001")/(pi*Q(".001")*m.sqrt()*Q(".12"))<Q("2.8")
    assert Q("1.001")/Q("1.4")<Q(".72")
    assert Q(".81")**25+Q(".99")<1

if __name__=="__main__":
    for f in (tilt,window,right,kernels):
        f()
        print(f.__name__,"PASS")
