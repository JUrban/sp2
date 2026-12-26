"""Directed primal mass split with a lower bound on the two imaginary rays."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"laplace"))
from contour import b1 as b,check,Q,C,pi,p,chi,r,eps
rho=b.sqrt()
m0=225*10**7
m1=25*10**8
L=Q("1.537")
lam=Q(".0159")
gam=Q(".004")
k=chi*L**2/2
H=k*L/3
t=Q(".995")*L
end=Q("2.5")
f0=k*eps/2+rho/(4*Q(".49"))
jmin=Q(".01")
xmax=Q("1.5")

def prepare(N):
    vals=[]
    length=2*L-jmin
    for branch in range(3):
      for i in range(N):
        x=Q(2*i+1,1)/(2*N)
        if branch==0:
            j=2*L
            z=C(j,-x*t)
            factor=t
        elif branch==1:
            j=jmin+length*x
            z=C(j,-t)
            factor=C(0,-length)
        else:
            z=C(0,-t-(end-t)*x)
            factor=end-t
        zz=z-eps
        S=(L**2+zz**2).sqrt()
        h=L/(S+zz)
        V=H*((h**3+3*h)/4-1)
        P=-(k*eps+chi*(eps*z**2-eps**2*z+eps**3/3))
        d=abs(z)
        R=36*rho**3*d**6+4*b*d**3+xmax*p*Q("10.3")*b*d**3/6
        e=Q(0,R.upper())
        A=V+P+(k-1+lam)*z-pi**4*rho*(z**4)/288-pi**4*b*(z**5)/225+f0+C(e,e)
        if branch==2:
            h=L/(S-zz)
            V=H*((h**3+3*h)/4-1)
            A=V+(lam-1)*z-chi*z**3/3-pi**4*rho*(z**4)/288-pi**4*b*(z**5)/225+f0+C(e,e)
        B=z+chi*rho*z**2
        W=(b*z*z).exp()*((1+r)/(r+S/L))**2
        if branch<2:assert j-p*Q("2.85")*rho*d**2/2>0
        vals.append((W*factor,A,B))
    return vals,1/(N*pi)

def credit(N):
    h=(1-r*r).sqrt()
    def tail(y):
        return (1+r)**2*L/(2*h)*((y+h*L)/(y-h*L)).log()
    def loss(y):
        return (-m1*b*b*(chi**2*y**4/(2*(1-chi*b*y**2))+gam*chi*y**2)).exp()
    mass=tail(L)+(1+r)**2*(L-t)/r**2
    total=(1+r)**2*(L-t)/r**2*loss(L)
    for i in range(N):
        a=L+(end-L)*i/N
        c=L+(end-L)*(i+1)/N
        total+=(tail(a)-tail(c))*loss(c)
    return total/mass

def verify(N):
    total,tiny,outer=check(m0,b,L,lam,gam,N=1024,parts="rays")
    scale=Q("2.58")
    weight0=scale*(m0*b).sqrt()
    fixed=Q("1.01")/L*total+weight0*tiny
    full=fixed+weight0*outer
    paid=full-weight0*outer*credit(128)
    print("Combined absolute contribution",fixed.str(12),full.str(12),paid.str(12),flush=True)
    vals,width=prepare(N)
    weight=scale*(m1*b).sqrt()*width
    M0=m0*rho**3
    M1=m1*rho**3
    high=Q(0)
    for W,A,B in vals[:2*N]:
        bound=(A-xmax*B).real
        assert bound<0
        high+=abs(W).upper()*(M0*bound.upper()).exp()
    print("High part", (high*weight).str(12),"combined",(high*weight+full).str(12),flush=True)
    assert high*weight+full<Q(".99")
    def cost(m,a):
        return weight*sum((W*(m*(A-a*B)).exp()).real.upper() for W,A,B in vals)
    def verify_cell(ml,mh,al,ah,depth=0):
        m,a=(ml+mh)/2,(al+ah)/2
        upper=cost(Q(m,(mh-ml)/2),Q(a,(ah-al)/2))
        if upper+paid<Q(".985"):
            return 1,upper
        assert depth<19,(ml,mh,al,ah,upper)
        if mh-ml>25*(ah-al):
            n,u=verify_cell(ml,m,al,ah,depth+1)
            p,v=verify_cell(m,mh,al,ah,depth+1)
        else:
            n,u=verify_cell(ml,mh,al,a,depth+1)
            p,v=verify_cell(ml,mh,a,ah,depth+1)
        return n+p,u.union(v).upper()
    cells,upper=verify_cell(M0,M1,-gam,xmax)
    print("Signed cells",cells,"worst",upper.str(12),"combined",(paid+upper).str(12),flush=True)

if __name__=="__main__":
    verify(1024)
    gain=gam*b*10**12/(2*Q(2).log())
    print("Linear gain",gain.str(15))
    assert 8867<gain<8868
