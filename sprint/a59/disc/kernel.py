"""Disk-coordinate derivative and integral errors for the saddle and pole."""
from params import *

def bounds():
    assert sum(abs(a) for a in coeff)<17000
    assert sum(j*abs(a) for j,a in enumerate(coeff))<48000
    assert coeff[1]>sum(abs(a)*Q(".18")**(j-1) for j,a in enumerate(coeff) if j>=2)
    # P - .5 = (1-d)(.5 + 2.349 d - 1.029 d^2 + 3.033 d^3 - 1.604 d^4).
    assert sum(coeff)==500
    assert Q(".001")/rho+e<Q(".58") and Q(".58")/(2*L)<Q(".18")
    assert Q("1.01")*rho<e
    assert 1+lam+k*b*L**2/2<Q("1.02")
    assert 1-lam-k/2-6*b-Q(".4")-44*b>0
    assert 2*k*L*L*b<1
    assert Q(".001")<rho*L/2
    assert 2/(b*L*L)<Q(".45")*m0
    assert (2*e*e/L**2).exp()<Q("1.001")
    assert Q(".45")*m0*Q(".0005")**2>(20000/b).log()
    assert rho*(1+r+e/L)+1/L<(1+r)*Q(10).sqrt()
    assert (6+38*Q("2.04"))*b+rho*k/L<(Q("2.5")-T*T)/2
    assert 2*T*T/3+300*Q("2.04")*b+24*b+Q(".001")<Q("1.67")
    assert 3*k*L*L*b*b/(4*Q(".95")**4)<Q(".001")
    assert (1+Q(".002")+6*b+rho*k/L+38*Q("2.04")*b)/(2*Q(".999"))<Q(".503")
    assert Q("1.4")*rho>Q(".00245")
    assert Q("1.4")**2*Q(".55")+Q("1.02")/(T-Q("3.5")*Q("1.4")*rho)<Q("1.76")
    assert Q("1.76")*b<Q(".00005") and p-Q("1.76")*b>1/Q("1.58")
    assert 2*Q("1.58")/3*(2*Q("1.76")**3).sqrt()<Q("3.49")
    X=Q(".5")/rho
    assert 9*17*2<313
    assert (1+96*L*(1+L/(2*X))/(Q(".5")*X))*(1+L*L/(2*X**2))**2<3
    for X,target in [(Q(8),Q(8)),(X,20*rho)]:
        ratio=1+96*L*Q(".58")/X**2
        norm=(1+L*L/(2*X**2))**2
        assert norm*(96*L/X**2+ratio*(2/X+Q("2.01")*rho))<target
    print("Saddle and outer bounds pass")

def derivative(lo,hi,n,m,target):
    # For r=.5 write the entire window after the Gaussian as W0=P(d)*F(d)^2.
    def disc(z):return z/(L+(L**2+z*z).sqrt())
    def F(d):return (1-d*d)/(1+d*d/3)
    worst=Q(0)
    for x in cells(lo,hi,n):
        base=disc(x)
        W0=P(base)*F(base)**2
        assert W0>0
        for y in cells(Q(0),Q(".58"),m):
            z=C(x,y)
            d=disc(z)
            u=F(d)
            du=-8*d/(3*(1+d*d/3)**2)
            v=P(d)
            dz=(1-d*d)**2/(2*L*(1+d*d))
            dw=(P1(d)*u*u+2*u*du*v)*dz
            val=(abs(dw)+Q("2.01")*rho*abs(u*u*v))/W0
            worst=max(worst,val.upper())
    print("Disk derivative",worst.str(10),flush=True)
    assert worst<target

def errors():
    for i,low in enumerate((".999",".5",".05",".00245")):
        v=Q(low)
        R=(m0*v).sqrt()
        h=Q(".001")*R
        assert h>1
        g=(Q(".48"),Q(".3"),Q(".3"),Q(".65"))[i]
        tailrate=Q(".3") if i==0 else g
        M=3 if i==3 else 313
        U=(Q("1.1")/rho,8/rho,Q(20),Q(20))[i]
        J=(6 if i==0 else 282)/(v*R)
        if i==3:
            J=(Q("1.67")+300*(v*v+Q(".000001")).sqrt())/(v*R)+300/Q(m0).sqrt()
        assert Q(".0005")*R**2>(626*R*10**6).log()
        assert Q(".2")*m0>(10**12*Q(m0).sqrt()/b).log()
        tail=Q(".000002")+(M+1)*(-tailrate*h*h).exp()/(tailrate*h)
        tail+=M*(-Q("8e-7")*R*R).exp()/(Q("8e-5")*R)
        err=U/(R*g)+J/(6*g*g)+tail
        pole=((pi/g).sqrt()*(U/R+J/(12*g))+tail)/(2*pi)
        print(low,"integral",err.str(9),"pole",pole.str(9))
        assert err<Q((".031",".515","1.052",".647")[i])
        assert pole<Q(".007" if i==0 else ".2")
    assert (pi/Q(".503")).sqrt()-Q(".031")>2*pi*Q(".392")
    assert (pi/Q("1.25")).sqrt()-Q("1.1")>2*pi*Q(".07")
    assert Q("1.001")*Q("1.007")*(1+Q("1.01")*b).sqrt()/Q(".392")<Q("2.58")
    assert Q(".001")*Q("1.7")/Q(".07")<Q("2.58")
    assert ((pi/Q(".3")).sqrt()+Q("1.1"))*Q("1.001")/(pi*Q(".001")*Q(m0).sqrt()*Q(".07"))<Q("2.58")
    print("Kernel floors and pole factors pass")

if __name__=="__main__":
    bounds()
    derivative(Q(0),Q(".58"),128,128,Q("1.1"))
    derivative(Q(".58"),Q(8),380,48,Q(8))
    errors()
