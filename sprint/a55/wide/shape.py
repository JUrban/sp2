"""Directed cost of a new notched contour at the lower dimension endpoints."""
from flint import arb as Q,acb as C,ctx
ctx.prec=168
if not __debug__: raise RuntimeError("Enable assertions")
pi = Q.pi()
T,p = pi/2,2/pi
chi = T*T/3
eps = Q(".002")
lam = Q(".017")
r = Q(".5")
a = Q(3)
l = Q("2.26742e-6")
b = Q("2.46902e-6")
lo = l.sqrt()
hi = b.sqrt()
def bounds():
    # Dimensionless z has |z| <= R.
    R=Q("3.4")
    assert a*a+Q("1.54")**2<R*R and hi*R<Q(".01")
    q=Q(".8")
    rem=(11/(6*q**5)+12*p/q**6)/(1-hi*R/q)
    assert rem<36
    # Extra upper error at all points of the small notch.
    gam=Q(".12")
    # I loss if q0*a is below one, using Z(1+j) >= T and
    # Re Z'' <= 2.85 on the local rectangle.
    loss=gam+p*Q("2.85")*Q("1.54")**2/2
    tail=loss**2*hi/(2*(1-loss*b))
    assert tail<Q(".0045")
    assert Q(".005")*lo>(loss+gam*a*hi)*b
    rest=36*hi**3*R**6+4*b*R**3+gam*p*Q("2.85")*hi*R**2/2
    print("Remainders",tail.str(9),rest.str(9))
    assert rest<Q(".003")

def check(m0,low,upper,L0,G0,printout=True,N=512):
    m=Q(m0)
    L=Q(L0)
    gam=Q(G0)
    t=L-Q(".01")
    k=chi*L**2/2
    H=k*L/3
    assert 1-lam-gam>k and Q("1.42")<L<Q("1.54")
    assert 0<gam<Q(".12")
    u=Q(low).sqrt()
    v=Q(upper).sqrt()
    M=m*u**3
    assert l<Q(low)+Q("1e-14") and Q(upper)<b+Q("1e-14")
    def segment(j,y):
        z=C(j,y)
        zz=z-eps
        S=(L**2+zz**2).sqrt()
        h=L/(S+zz)
        A=H*(((h**3+3*h)/4).real-1)
        P=-(k*eps+chi*(eps*z**2-eps**2*z+eps**3/3).real)
        rho=Q((u+v)/2,(v-u)/2+Q("1e-20"))
        assert rho.contains(u) and rho.contains(v)
        F=A+P-pi**4*rho*(z**4).real/288-pi**4*rho**2*(z**5).real/225+Q(".003")
        if not j>Q(".005"):
            F+=Q(".0045")
        assert F<Q("-.2")
        weight=(1+r)**2/abs(r+S/L)**2
        return weight.upper()*(M*(F.upper()+Q(".002"))).exp()
    left=Q(0)
    horiz=Q(0)
    for i in range(N):
        x=Q(2*i+1,1)/(2*N)
        left+=segment(a,x*t)
        horiz+=segment(x*a,t)
    left*=t/(N*pi)*(a*a*b).exp()
    horiz*=a/(N*pi)*(a*a*b).exp()
    tailcost=H*(1-(1-(t/L)**2)**Q("1.5"))-k*eps/2
    assert tailcost>Q(".2")
    h=(1-r*r).sqrt()
    mass=(1+r)**2/pi*((L-t)/r**2+L/(2*h)*((1+h)/(1-h)).log())
    outer=mass*(-M*(tailcost-Q(".002"))).exp()
    B=left+horiz+outer+Q("1e-6")
    normalized=B*(Q(".72")+Q("2.8")*m.sqrt()*v)
    if printout:
        print("m",m0,"L",L0,"gamma",G0,"scaled boundary integrals",
              *(x.str(9) for x in (left,horiz,outer)),"cost",normalized.str(12))
    return normalized


if __name__=="__main__":
    from audit import detours
    X,Y=detours()
    bounds()
    for B,low,high,rows in [
        (X,"2.46901e-6","2.46902e-6",[
            (39,"1.53",".014",24934),
            (40,"1.52",".03",53430),
            (50,"1.45",".11",195912)]),
        (Y,"2.26742e-6","2.26743e-6",[
            (45,"1.53",".014",22898),
            (50,"1.48",".08",130848)])]:
        assert Q(low)<B<Q(high)
        for M,L,g,units in rows:
            assert check(M*10**8,low,high,L,g)<Q(".99")
            G=Q(g)*B*10**12/(2*Q(2).log())
            print("Linear gain in 1e-12 units",G.str(13))
            assert units<G<units+1
