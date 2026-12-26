"""Independent kernel and pole verification for all contour rows."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"notch"))
from shape import I, T, p, pi, chi, r, eps, log, upper_exp_neg

small, large=I("2.26742e-6"),I("3.2e-6")
rho=large.sqrt()
A,L=I(".24"),I("1.54")
m=I(225*10**7)
lam=I(".019")

def check():
    # Global curvature, derivative and contour comparisons.
    assert 8*I("3.5")*rho<p and I("1.01")*rho<eps
    assert 1+lam+L**2*large/2<I("1.02")
    assert chi*L*L/2<1 and 2*L**2*large<1
    assert I("1.01")-44*I("1.01")**2*large>1
    assert 1-lam-I(".5")-6*large-I(".4")-44*large>0
    assert I(".001")+rho/I("1.96")<I(".002")
    assert I(".31")-328*large>I(".3") and I(".011")-328*large>I(".008")
    assert I(".0012")+large+I("2.04")*large*6<I(".0013")
    assert (T-I("3.5")*I(".05")-I(".015"))/2-328*large>I(".65")
    assert (6+38*I("2.04"))*large+rho*chi*L/2<(I("2.5")-T*T)/2
    assert T*T+87*large/I(".02")<I("2.5")
    assert I(".7")*T*T+87*large/I(".0021")<I("2.5")
    assert I("1.4")*small.sqrt()>I(".0021")
    assert I(".55")*I("1.4")**2+I("1.02")/(T-I("3.5")*I("1.4")*rho)<I("1.76")
    assert p-I("1.76")*large>1/I("1.58")
    assert 2*I("1.58")*(2*I("1.76")**3).sqrt()/3<I("3.49")
    # Local Taylor estimates near w=0 and 1.
    z=I(".0251")
    assert 2*T**3+16*T**5*z/5+1440*z*z/(2*I(".77")**5)<I("10.3")
    assert 2*T**3/3+I("10.3")*z<I("2.85")
    assert 42/I(".4")**3<657
    assert pi*pi/3-2+657*I(".001")<2
    assert pi*pi/3-2+657*I(".002")<3
    assert 2*p-2*T/3>I(0) and 2*p-2*T/3+I(".3")<2
    assert I(".001")/p+I("2.04")*large<I(".002")
    assert (1-I(".002")-6*large-I(".004"))/2/I("1.001")>I(".49")
    assert (1+I(".002")+6*large+rho*chi*L/2+38*I("2.04")*large)/2/I(".999")<I(".503")
    assert 3+I(".6")+24*large+2*chi<6 and I(".49")-I(".001")/I(".999")>I(".48")
    assert 88+300*p+24*large+2*chi<282
    assert 2*chi+300*I("2.04")*large+24*large+I(".001")<I("1.67")
    # Window derivative, reciprocal and tail comparisons.
    assert rho*(r+1+eps/A)+1/A<(1+r)/I(".05").sqrt()
    assert ((1+r)/(r+I(".75").sqrt()))**2<I("1.21")
    assert I("1.21")*(I("2.01")*rho*L+2/(r+I(".866")))<I("1.8")
    assert (1+2*L*L*large)**2<I("1.01")
    assert I("1.01")*(I("2.01")+4)<7
    assert 1-88*I(".001")-6*large>I(".9")
    assert 2/(small*A**2)<I(".45")*m
    assert (2*eps**2/A**2).exp()<I("1.001")
    assert I(".45")*m*I(".0005")**2>log(20000/small)
    print("Geometric and local bounds pass")

def integrate(short):
    # short=True gives the lower threshold with a sharper central model.
    base=m if short else I(25*10**8)
    for k,v0 in enumerate((".999",".5",".05",".0021")):
        v=I(v0)
        q=(base*v).sqrt()
        d=q*v
        height=I(".001")*q
        assert height>1 and I(".001")*base.sqrt()<I("62.5")
        M=I("1.01") if k==3 else I(9)
        Uell=I("1.8")/(125*v.sqrt()) if k<2 else 7/q
        J=282/d
        g=g0=I(".3")
        if k==0 and short:
            g=I(".48")
            J=6/d
        if k==3:
            J=I("1.67")/d+300/base.sqrt()+300*(1/(base*v)+I("1e-6")/(base*v**3)).sqrt()
            g=g0=I(".65")
        assert I(".0005")*q*q>log(18*q*10**6)
        assert I(".2")*base>log(20000*base.sqrt()/small*10**6)
        tail=(M+1)*upper_exp_neg(g0*height**2)/(g0*height)
        tail+=M*upper_exp_neg(I("8e-7")*q*q)/(I("8e-5")*q)+I("2e-6")
        cost=Uell/g+J/(6*g*g)+tail
        pole=((pi/g).sqrt()*(Uell+J/(12*g))+tail)/(2*pi)
        print(v0,"kernel",cost.display(),"pole",pole.display())
        assert cost<I("1.01" if short else ".96") and pole<I(".2")
        if k==0:
            assert cost<I(".031" if short else ".07") and pole<I(".007" if short else ".012")
    first=I(".392" if short else ".365")
    other=I(".08" if short else ".09")
    error=I("1.01" if short else ".96")
    coeff=I("2.58" if short else "2.8")
    assert (pi/I(".503" if short else ".55")).sqrt()-I(".031" if short else ".07")>2*pi*first
    assert (pi/I("1.25")).sqrt()-error>2*pi*other
    assert I("1.001")*I("1.007" if short else "1.012")*(1+I("1.01")*large).sqrt()/first<coeff
    assert I("1.70")*I(".001")/other<coeff
    assert ((pi/I(".3")).sqrt()+error)*I("1.001")/(I(".001")*pi*base.sqrt()*other)<coeff
    assert I("1.001")/I(".995")<I("1.01")
    print("Reconstruction coefficient",coeff.display())

if __name__=="__main__":
    check()
    integrate(True)
    integrate(False)
