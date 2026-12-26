"""Directed analytic quadrature remainder and three contour bounds."""
from check import *

def remainder():
    assert sum(2*h for _,h in mesh()).contains(Y)
    assert Q("4.54")*(rad/(L-rad)).sqrt()<Q(".63")
    assert Q("4.54")/(L-Q(".63"))<Q("4.6")
    assert r-Q(".63")/L>Q(".11")
    assert (rad/(L-rad)).sqrt().exp()<Q("1.15")
    assert 4*Q(".03")<L and (Y+rad)*rho<Q(".008")
    P=sum(abs(a)*Q("4.6")**i for i,a in enumerate(params))
    assert P*Q(".000064").exp()*((1+r)/Q(".11"))**2<Q("2e6")
    # D'-pZ' estimate from F'''' and the endpoint identities.
    q=Q(".77")
    change=(264/q**4+1440*p/q**5)*Q(".008")
    assert 7*pi**4/60+16*p*T**5/5+change<70
    assert (chi+70*Q(".008")/6)*(Y+rad)**2+3+lam+k*Q("1.15")**2/2<25
    assert p*(T+Q("2.85")*Q(".008"))<Q("1.02")
    assert M1*f0+437*chi*rho*Y*Y+rad*(M1*25+437*Q("1.02"))<36
    coeff=Q(2)**(2*deg)*Q(factorial(deg))**4/((2*deg+1)*Q(factorial(2*deg))**2)
    loss=norm*Y*Q("2e6")*Q(36).exp()*coeff
    print("Quadrature loss",loss.str(10))
    assert loss<Q(".0001")
    t=Q(22)
    d=((1-t*b).log()+t*b)/rho**3
    assert -M1*d-235*t*rho<0

def normalized_tail(N):
    # y=L/s. The square root is continued to s=0 in this expression.
    total=Q(0)
    for i in range(N):
        s=(L/Y)*Q(2*i+1,1)/(2*N)
        z=C(eps*s/L,1)
        S=C(0,1)*(-z*z-s*s).sqrt()
        v=z/(s+S)
        mag=(1+r)**2*abs(poly(v))/abs(r*s+S)**2
        total+=mag.upper()
    total*=L*(L/Y)/N
    d=D-k*eps/2-f0
    assert M0*d>1
    return total*(-M0*d).exp()/pi

def original_axis(y):
    z=C(eps,y)
    S=(L*L+z*z).sqrt()
    v=z/(L+S)
    return abs(poly(v))*(1+r)**2/abs(r+S/L)**2

def high_part(N):
    # For q >= p*(1+36b), pointwise bound on the central imaginary segment.
    hi=Q(0)
    for i in range(N):
        y=Y*Q(2*i+1,1)/(2*N)
        gap=(1+Xmax*b)*(1-chi*b*y*y)-1
        assert gap>0
        z=(1-(y/L)**2).upper()
        if z>0:val=z*z.sqrt()
        else:val=Q(0)
        E=f0+D*(val-1)+k*eps/2-gap*gap/(2*(1+gap)*rho**3)
        assert E<0
        hi+=original_axis(y).upper()*(M0*E.upper()).exp()
    return hi*Y/(N*pi)

def pole(N):
    a=Q("1.45")
    t=Q(".995")*L
    assert a*a+t*t<Q("3.5")**2
    assert t>a and a-rho>Q("1.44")
    def segment(j,y):
        z=C(j,y)
        zz=z-eps
        S=(L**2+zz**2).sqrt()
        h=L/(S+zz)
        V=D*(((h**3+3*h)/4).real-1)
        P=-(k*eps+chi*(eps*z**2-eps**2*z+eps**3/3).real)
        f=gam+p*Q("2.85")*y**2/2
        loss=(f-j*(1-gam*b)/rho).upper()
        extra=Q(0) if loss<0 else rho*abs(loss)**2/(2*(1-b*f))
        d=abs(z)
        R=36*rho**3*d**6+4*b*d**3+gam*p*Q("2.85")*rho*d**2/2
        F=V+P+(k-1+lam+gam)*j-pi**4*rho*(z**4).real/288-pi**4*b*(z**5).real/225+R+extra
        assert F+f0<0
        weight=(1+r)**2*abs(poly(-zz/(L+S)))/abs(r+S/L)**2
        return weight.upper()*(M0*(F.upper()+f0)).exp()
    left=horiz=axis=Q(0)
    for i in range(N):
        x=Q(2*i+1,1)/(2*N)
        left+=segment(a,x*t)
        horiz+=segment(x*a,t)
        axis+=original_axis(t+x*(Y-t)).upper()
    left*=t/(N*pi)*(a*a*b).exp()
    horiz*=a/(N*pi)*(a*a*b).exp()
    d=D*(1-(1-(t/L)**2)**Q("1.5"))-k*eps/2-f0
    assert d>0
    axis*=(Y-t)/(N*pi)*(-M0*d).exp()
    return left+horiz+axis

def main():
    remainder()
    N=2048
    tail=normalized_tail(N)
    high=high_part(N)
    inside=pole(N)
    pole_cost=(inside+tail+Q("1e-6"))*Q("1.001")/Q("1.44")
    ray_cost=scale*(m0*b).sqrt()*(tail+Q("1e-6"))
    high_cost=scale*(m1*b).sqrt()*high
    print("Pole, rays, high",pole_cost.str(10),ray_cost.str(10),high_cost.str(10))
    print("Sum",(pole_cost+ray_cost+high_cost).str(10))
    assert pole_cost+ray_cost+high_cost<Q(".191")
    gain=(gam*b+(2*pi*m1).log()/(2*m1))/(2*Q(2).log())
    print("Density gain",gain.str(15))
    assert Q("5.963e-9")<gain<Q("5.964e-9")

if __name__=="__main__":main()
