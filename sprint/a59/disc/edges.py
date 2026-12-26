"""Absolute comparisons and independent Cauchy and quadrature constants."""
from params import *
from math import comb
from central import power

def remainder():
    # Bound analytic continuation on the quadrature disks.
    a=Q(".03")
    z=Y+e+a
    tau=(a/(L-a)).sqrt()
    change=tau*z
    assert change<Q(".63") and tau.exp()<Q("1.15")
    assert z/(L-change)<Q("4.6") and r-change/L>Q(".11")
    assert rho*(Y+a)<Q(".008")
    amp=sum(abs(q)*Q("4.6")**i for i,q in enumerate(coeff))/1000
    assert amp*Q(".000064").exp()*((1+r)/Q(".11"))**2<2_000_000
    R=Q(".77")
    assert 7*pi**4/60+16*p*T**5/5+Q(".008")*(264/R**4+1440*p/R**5)<70
    assert (chi+70*Q(".008")/6)*(Y+a)**2+3+lam+k*Q("1.15")**2/2<25
    assert p*(T+Q("2.85")*Q(".008"))<Q("1.02")
    assert M1*f0+437*chi*rho*Y**2+a*(25*M1+437*Q("1.02"))<36
    for degree in (48,50):
        eta=Q(4)**degree/((2*degree+1)*comb(2*degree,degree)**2)
        err=norm*Y*2_000_000*Q(36).exp()*eta
        assert err<Q(".0001" if degree==48 else ".000004")
        print("Degree",degree,"error",err.str(12))
    gain=(gamma*b+(2*pi*m1).log()/(2*m1))/(2*Q(2).log())
    print("Gain",gain.str(15))
    assert Q("8.867e-9")<gain<Q("8.868e-9")
    assert (1-gamma*b)*(1+b)>1
    assert 1<k<Q("1.09") and f0<Q(".002")

def costs(n):
    v=Q("1.45")
    t=L*199/200
    H=k*L/3
    # Other boundaries, including the operator constant plus diagonal.
    arc=m0*b*(lam*Q(".46")-f0*rho)
    right=m0*b*(lam-(Q("3.49")+f0)*rho)
    assert arc>3 and right>3
    assert 8*61*(-arc).exp()/rho<Q("5e-7")
    assert 5*m0*m0*(-right).exp()/rho<Q("5e-7")
    assert v-rho>Q("1.44") and t>v and Q(".25")>t*rho
    assert 17*((1+r)*L*rho/Q(".46"))**2<Q(".01")
    other=Q("1e-6")
    # Outer rays with s=1/y, continuous at infinity.
    def outer_piece(s):
        z=C(e*s,1)
        S=C(0,1)*(-z*z-(L*s)**2).sqrt()
        d=z/(L*s+S)
        return abs(P(d))*((1+r)*L/abs(r*L*s+S))**2
    D=H-k*e/2-f0
    assert M0*D>1
    outer=sum(outer_piece(s).upper() for s in cells(Q(0),1/Y,n))*(-M0*D).exp()/(Y*n*pi)
    def window(z):
        S=(L*L+z*z).sqrt()
        return abs(P(z/(S+L)))*((1+r)*L/abs(r*L+S))**2
    # High energies. Use the extra real gap penalty with the exact modulus of the Gaussian.
    def high_piece(y):
        q=(1+36*b)*(1-chi*b*y**2)-1
        assert q>0
        z=(1-(y/L)**2).upper()
        drop=H*(z*z.sqrt() if z>0 else Q(0))-D
        cost=drop-q*q/(2*(1+q)*rho**3)
        assert cost<0
        return window(C(e,y)).upper()*(M0*cost.upper()-b*y*y).exp().upper()
    high=sum(high_piece(y) for y in cells(Q(0),Y,n))*Y/(n*pi)
    # Displaced pole contour. Use the unreflected V directly and the degree-13 series.
    def segment(zeta):
        x=rho*zeta
        z=e-zeta
        S=(L*L+z*z).sqrt()
        V=chi/6*(S**3-z**3-3*L*L*z/2-L**3)
        val=C(0)
        for t in reversed(power):
            val=val*x+t
        d=abs(x).upper()
        assert d<Q(".008")
        R=Q(".8")
        err=(11*R/14+12*p)*(d/R)**14/(1-d/R)
        A=(V+zeta**3*val+(lam-1)*zeta).real+f0+(err+4*b*d**3)/rho**3
        # B=(pZ-1)/rho. Keep its quadratic term and the full cubic remainder.
        B=(zeta+chi*rho*zeta**2).real
        rem=p*Q("10.3")*d**3/(6*rho)
        deficit=(gamma*b-(1-gamma*b)*rho*(B-rem)).upper()
        correction=deficit**2/(2*(1-deficit)*rho**3) if deficit>0 else Q(0)
        exponent=A+gamma*(B+rem)+correction
        assert exponent<0
        return window(z).upper()*(M0*exponent.upper()+(x*x).real.upper()).exp()
    left=sum(segment(C(v,y)) for y in cells(Q(0),t,n))*t/(pi*n)
    top=sum(segment(C(j,t)) for j in cells(Q(0),v,n))*v/(pi*n)
    rate=D-H*(1-(t/L)**2)**Q("1.5")
    assert rate>0
    axis=sum(window(C(e,y)).upper() for y in cells(t,Y,n))*(Y-t)/(pi*n)*(-M0*rate).exp()
    pole=(other+outer+axis+left+top)*Q("1.001")/Q("1.44")
    rays=(other+outer)*Q("2.58")*(m0*b).sqrt()
    hi=high*Q("2.58")*(m1*b).sqrt()
    print("Pole",pole.str(10),"tail",rays.str(10),"high",hi.str(10))
    print("Total", (pole+rays+hi).str(10))
    assert pole+rays+hi<Q(".192")

if __name__=="__main__":
    remainder()
    costs(16384)
