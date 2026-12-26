"""Variable local shift and square-root correction."""
from flint import acb as C
from kernel_check import Q,pi,chi,p,T,r,eps,A,B,lo,hi
def slope(y,c):
    return Q("1.072076")*pi*Q(c)/(2*(pi*Q(y)).cosh()**2)
b1=slope("2.13855",".3124486")
b2=slope("2.13758",".3124486")
b3=slope("2.17363",".3129091")
b4=slope("2.18727",".3130743")

def check(m0,b,L0,lam0,gam0,N=512,parts=False):
    m,L,lam,gam=map(Q,(m0,L0,lam0,gam0))
    rho=b.sqrt()
    assert m0>=(225*10**7 if parts=="rays" else 25*10**8) and m.sqrt()*L*rho>125
    assert A<L<B and lo<rho<hi
    t=Q(".995")*L
    a=2*L
    k=chi*L**2/2
    H=k*L/3
    assert 0<lam<=Q(".019001") and 0<gam<1-lam-k
    M=m*rho**3
    f0=k*eps/2+rho/(4*Q(".49"))
    assert f0<Q(".002")
    rhs=(10*m**2*10**6/rho).log()
    if parts=="rays":
        assert b is b1
        assert m*b*(Q(".46")*lam-f0*rho)>(16*61*10**6/rho).log()
    else:
        assert m*b*(Q(".46")*lam-f0*rho)>rhs
    assert m*b*(lam-(Q("3.49")+f0)*rho)>rhs
    assert 1/(Q(".995")*L*rho)>4
    assert (a*a+t*t).sqrt()<Q("3.5") and Q("3.5")*rho<Q(".01")
    q=Q(".8")
    assert (11/(6*q**5)+12*p/q**6)/(1-Q(".01")/q)<36
    def segment(j,y):
        z=C(j,y)
        zz=z-eps
        S=(L**2+zz**2).sqrt()
        h=L/(S+zz)
        V=H*(((h**3+3*h)/4).real-1)
        P=-(k*eps+chi*(eps*z**2-eps**2*z+eps**3/3).real)
        f=gam+p*Q("2.85")*y**2/2
        loss=(f-j*(1-gam*b)/rho).upper()
        extra=Q(0) if loss<0 else rho*abs(loss)**2/(2*(1-b*f))
        d=abs(z)
        R=36*rho**3*d**6+4*b*d**3+gam*p*Q("2.85")*rho*d**2/2
        F=V+P-pi**4*rho*(z**4).real/288-pi**4*b*(z**5).real/225+R+extra
        assert M*(F+f0)<Q("-.5"),(j,y,F,f0)
        weight=(1+r)**2/abs(r+S/L)**2
        return weight.upper()*(M*(F.upper()+f0)).exp()
    left=Q(0)
    horiz=Q(0)
    for i in range(N):
        x=Q(2*i+1,1)/(2*N)
        left+=segment(a,x*t)
        horiz+=segment(x*a,t)
    left*=t/(N*pi)*(a*a*b).exp()
    horiz*=a/(N*pi)*(a*a*b).exp()
    tailcost=H*(1-(1-(t/L)**2)**Q("1.5"))-k*eps/2
    assert M*(tailcost-f0)>Q(".5")
    h=(1-r*r).sqrt()
    mass=(1+r)**2/pi*((L-t)/r**2+L/(2*h)*((1+h)/(1-h)).log())
    outer=mass*(-M*(tailcost-f0)).exp()
    total=left+horiz+outer+Q("1e-6")
    normalized=total*(Q("1.01")/L+Q("2.8")*m.sqrt()*rho)
    G=gam*b*10**6/(2*Q(2).log())
    if parts:
        assert Q(".01")<a
        tiny=sum(segment(Q(".01")*Q(2*i+1,1)/128,t) for i in range(64))
        tiny*=Q(".01")/(64*pi)*(a*a*b).exp()
        if parts=="rays":
            return total,tiny+Q("1e-6"),outer
        return total, left+tiny+outer+Q("1e-6")
    return normalized,G

rows=[
(b1,27,".018","1.5390",".0078"),
(b1,28,".017","1.5263",".0248"),
(b1,30,".016","1.4934",".0667"),
(b1,40,".012","1.3615",".2256"),
(b1,50,".011","1.2665",".3292"),
(b1,75,".0095","1.1131",".4808"),
(b1,100,".0085","1.0142",".5684"),
(b1,150,".008","0.8913",".6652"),
(b1,200,".0075","0.8139",".7199"),
(b1,250,".00725","0.7582",".7562"),
(b1,400,".007","0.6542",".8169"),
(b2,500,".0067","0.6086",".8408"),
(b2,1000,".0067","0.4932",".8931"),
(b2,2000,".0067","0.4045",".9259"),
(b2,5000,".0067","0.3209",".9508"),
(b2,10000,".0067","0.2828",".9603"),
(b2,20000,".0067","0.2689",".9634"),
(b2,50000,".0067","0.2600",".9654"),
(b2,100000,".0067","0.2575",".9659"),
(b4,45,".015","1.5225",".0316"),
(b4,50,".014","1.4718",".0950"),
(b4,75,".010","1.2918",".3036"),
(b4,100,".009","1.1777",".4205"),
(b4,200,".0075",".9432",".6265"),
(b4,500,".006",".7049",".7895"),
(b4,1000,".0058",".5680",".8614"),
(b4,2000,".0056",".4603",".9071"),
(b4,5000,".0055",".3551",".9425"),
(b4,10000,".0055",".3006",".9572")]

if __name__=="__main__":
    for b,m,lam,L,gam in rows:
        assert Q(lam)<Q(".019") and (b is not b2 or m>=500)
        val,gain=check(m*10**8,b,L,lam,gam)
        assert val<Q(".99")
        y=int(float(gain)*10**6)
        assert y<gain*10**6<y+1
        print("|",2*m,"|",L,"|",lam,"|",gam,"|",f"{y//10**6}.{y%10**6:06}","|",val.str(8),"|")
