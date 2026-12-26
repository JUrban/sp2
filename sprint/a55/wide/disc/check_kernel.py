"""Directed kernel constants with a polynomial window in the slit plane."""
from check import *

def derivative(x):
    return sum(i*a*x**(i-1) for i,a in enumerate(params) if i)

def derivative_grid():
    # Real-axis lower bounds. Up to x=.58 the disk variable is <=.18.
    assert Q(".58")/(2*L)<Q(".18")
    assert params[1]>sum(abs(params[i])*Q(".18")**(i-1) for i in range(2,len(params)))
    assert (sum(abs(c) for c in params)<17 and sum(i*abs(c) for i,c in enumerate(params))<48)
    for i in range(2048):
        assert poly(Q(2*i+1,1)/4096)>Q(".49")
    # Certified derivative times rho, relative to the real-axis window.
    assert Q(".001")/rho+eps<Q(".58")
    def bound(x,t):
        z=C(x,t)
        S=(L**2+z**2).sqrt()
        h=z/(S+L)
        P=poly(h)
        Z=derivative(h)*L/(S*(S+L))-2*P*z/(S*(S+r*L))
        s=(L**2+x**2).sqrt()
        return (abs(Z)+Q("2.01")*rho*abs(P))*((s+r*L)/abs(S+r*L))**2/poly(x/(s+L))
    def region(X,Y,n,m):
        best=Q(0)
        for i in range(n):
            x=X+(Y-X)*Q(2*i+1,1)/(2*n)
            for j in range(m):
                t=Q(".58")*Q(2*j+1,1)/(2*m)
                best=best.max(bound(x,t).upper())
        print("Derivative",X.str(5),Y.str(5),best.str(7),flush=True)
        return best
    assert region(Q(0),Q(".58"),96,96)<Q("1.1")
    assert region(Q(".58"),Q(8),256,32)<Q(8)
    # x >= 8. Bound the ratio of the two analytic factors explicitly.
    for X in (Q(8),Q(".5")/rho):
        amp=1+L**2/(2*X**2)
        assert abs(1+L/(2*X))*L/X<Q(".23")
        # |poly(h)| <= poly(x/(s+L))+48*2*L*(1+L/(2*X))/X
        ratio=1+48*L*Q(".58")/(Q(".49")*X**2)
        deriv=amp**2*(48*L/(Q(".49")*X**2)+ratio*(2/X+Q("2.01")*rho))
        print("Outer",X.str(5),deriv.str(8),ratio.str(8))
        if X<9:assert deriv<8
        else:
            assert deriv<20*rho
            assert (1+96*L*(1+L/(2*X))/(Q(".49")*X))*amp**2<3
    assert 9*17/Q(".49")<313

m=Q(m0)
hi=lo=rho
A=B=L
l=b
v0=Q(".00245")

def tilt():
    assert chi*B**2/2<Q("1.09")
    assert eps>Q("1.01")*hi
    assert 8*hi*Q("3.5")<p
    assert lam+1+k*hi**2*B**2/2<Q("1.02")
    assert Q("1.01")-44*Q("1.01")**2*b>1
    assert 1-lam-Q(".545")-6*b-Q(".4")-44*b>0
    assert f0<Q(".002")
    assert 1-88*Q(".001")-6*b>Q(".9")
    assert 2*Q("1.02")*19*2+250<328
    assert Q(".31")-328*b>Q(".3") and Q(".011")-328*b>Q(".008")
    assert Q(".0012")+b+Q("2.04")*b*6<Q(".0013")
    assert b*Q("1.01")*b+lam*b+hi**3<Q("1e-6")
    assert 7+8+Q(".0012")/Q(".05")+(lam+Q(".545"))*b<16
    assert 2*k*B**2*hi**4<b
    assert 7+38*Q("2.04")<87
    assert (6+38*Q("2.04"))*b+hi*chi*B/2<(Q("2.5")-T*T)/2
    assert T*T+87*b/Q(".02")<Q("2.5")
    assert Q(".7")*T*T+87*b/v0<Q("2.5")
    assert (1+2*Q(".001")+6*b+hi*chi*B/2+38*Q("2.04")*b)/(2*Q(".999"))<Q(".503")
    assert (T-Q("3.5")*Q(".05")-Q(".015"))/2-328*b>Q(".65")
    # Through height .001 along real saddles.
    assert 88+300*p+24*b+2*chi<282
    assert 3*k*(B*hi)**2*hi**2/(4*Q(".95")**4)<Q(".001")
    assert 2*T*T/3+300*Q("2.04")*b+24*b+Q(".001")<Q("1.67")
    R=Q(".74")
    assert Q(".051")+R<Q(".8")
    assert 7*pi**4/60+16*p*T**5/5+Q(".051")*(264/R**4+1440*p/R**5)<300

def window():
    assert Q(".75").sqrt()>Q(".866")
    assert hi*(r+1+eps/A)+1/A<Q(".7")*(1+r)/Q(".05").sqrt()
    assert Q(".001")<B*rho/2
    assert 2/(l*A**2)<Q(".45")*m
    assert (2*eps**2/A**2).exp()<Q("1.001")
    assert Q(".45")*m*Q(".0005")**2>(20000/l).log()
    assert Q("1.01")*hi<A
    assert Q(".001")<rho*L/2

def right():
    assert Q("1.4")*lo>v0
    assert Q("1.4")*hi<Q(".01")
    assert Q(".55")*Q("1.4")**2+Q("1.02")/(T-Q("3.5")*Q("1.4")*hi)<Q("1.76")
    assert p-Q("1.76")*b>1/Q("1.58")
    assert Q("1.76")*b<Q(".5")*Q(".01")**2
    assert 2*Q("1.58")*(2*Q("1.76")**3).sqrt()/3<Q("3.49")
    assert (1+r)**2*B**2*hi**2*17/Q(".46")**2<Q(".01")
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
    for v,U,g in [(Q(".999"),Q("1.1")/rho,Q(".48")),
                  (Q(".5"),Q(8)/rho,Q(".3")),
                  (Q(".05"),Q(20),Q(".3")),
                  (v0,Q(20),Q(".65"))]:
        q=(m*v).sqrt()
        J=282/(m*v**3).sqrt()
        if v>Q(".9"):J=6/(m*v**3).sqrt()
        if v<Q(".01"):
            J=(Q("1.67")+300*(v*v+Q("1e-6")).sqrt())/(m*v**3).sqrt()+300/m.sqrt()
        scale=Q(3) if v<Q(".01") else Q(313)
        R=Q(".001")*m.sqrt()*v.sqrt()
        g_tail=Q(".3") if v>Q(".9") else g
        tail=(scale+1)*(-g_tail*R**2).exp()/(g_tail*R)
        tail+=scale*(-Q(".008")*Q("1e-4")*q**2).exp()/(Q(".008")*Q(".01")*q)
        assert Q(".0005")*q**2>(626*q*10**6).log()
        assert Q(".2")*m>(1000000*m.sqrt()/l*10**6).log()
        assert R>1
        tail+=Q("2e-6")
        diff=U/(q*g)+J/(6*g*g)+tail
        err=((pi/g).sqrt()*(U/q+J/(12*g))+tail)/(2*pi)
        print("v",v.str(5),"Taylor integral",diff.str(9),"pole error",err.str(9))
        if v>Q(".9"):
            assert diff<Q(".031") and err<Q(".007")
        assert diff<Q("1.1") and err<Q(".2")
    assert (pi/Q(".503")).sqrt()-Q(".031")>2*pi*Q(".392")
    assert (pi/Q("1.25")).sqrt()-Q("1.1")>2*pi*Q(".07")
    assert Q("1.001")*Q("1.007")*(1+Q("1.01")*b).sqrt()/Q(".392")<Q("2.58")
    assert Q(".001")*Q("1.70")/Q(".07")<Q("2.58")
    assert ((pi/Q(".3")).sqrt()+Q("1.1"))*Q("1.001")/(pi*Q(".001")*m.sqrt()*Q(".07"))<Q("2.58")
    assert Q("1.001")/Q("1.44")<1
    assert Q(".81")**25+Q(".99")<1


    assert m*b*(lam-(Q("3.49")+f0)*rho)>(10*m**2*10**6/rho).log()
    assert m*b*(Q(".46")*lam-f0*rho)>(16*61*10**6/rho).log()
if __name__=="__main__":
    for f in (tilt,window,right,kernels,derivative_grid):
        f()
        print(f.__name__,"PASS")
