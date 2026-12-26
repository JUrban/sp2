"""Full-derivative proof of the adaptive bank budget with explicit midpoint tail."""
import ast
from pathlib import Path
from flint import acb as C, arb as A, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
ctx.threads=1
ctx.prec=162
source=Path(__file__).resolve().parents[2]/"lead/adaptive/data.py"
data={e.targets[0].id:ast.literal_eval(e.value)
      for e in ast.parse(source.read_bytes()).body if isinstance(e,ast.Assign)}
verts=[C(x,v)/10**8 for v,x in data["vertices"]]
poles=[(C(x*t,y*b)/10**12,A(d)/(2*10**12)) for b,t,d in data["terms"]
       for x in (-1,1) for y in (-1,1)]
pi=A.pi()
I=C(0,1)
H=(pi*A("2.135625")).cosh()
cost=A(".3124226")/H
poly=[(1,A("1.002065")),(3,A("-.002413")),(5,A(".000385")),(7,A("-.000037"))]
T=A(".00122")
tail=6*T**5/(5*(1-T**2))
assert tail<A("4e-15")


def bank(a,derivative):
    zeta=(1+a*a).sqrt()
    xi=I*zeta/(H+(H**2-zeta**2).sqrt())
    W=xi.log()/(I*pi)
    Z=I*(1+1/(W-1))*(1+xi)/(1-xi)
    if derivative is None:
        # D(W)=-log(W-1)+odd primitives modulo an imaginary constant.
        D=(-((W-1).log())+2*xi*(W+I/pi)+2*xi**3/3*(W+I/(3*pi))).real
        return (2*(abs(Z)-Z.imag)).log()/2-D
    dw=a*derivative/(I*pi*(1+a*a)*(1-(1+a*a)/H**2).sqrt())
    # d log|Z-i| - d Re D as a single analytic derivative.
    term=1+(2*W-1)*xi
    E=(((2+I*pi*(2*W-1))*xi/term+I*pi*xi/(1-xi)
        -2*I*pi*W*xi/(1-xi*xi))*dw).real
    logZ=(1/W-1/(W-1)+2*I*pi*xi/(1-xi*xi))*dw
    r=abs(Z)-1
    penalty=-r*(abs(Z)*logZ.real-r*(Z*logZ/(Z-I)).real)/(2*(abs(Z)-Z.imag))
    return E+penalty


def price(a,derivative):
    zeta=(1+a*a).sqrt()
    j=1/(zeta+a)
    if derivative is None:
        return (sum(c*j**n for n,c in poly)+sum(d/(a-p) for p,d in poles)).real
    # j'(a)=-j/zeta. Pole expansion is in simple fractions.
    return -(derivative*(sum(c*n*j**n for n,c in poly)/zeta
                   +sum(d/((a-p)*(a-p)) for p,d in poles))).real


def segment(g,h):
    w=h-g
    def step(center,radius):
        m=g+w*center
        spread=(-radius).union(radius)
        a=m+w*spread
        dp=price(a,w)
        p=price(m,None)
        bound=p+dp*spread
        if 0<bound<A("1.125"):
            f=bank(m,None)-cost*p
            df=bank(a,w)-cost*dp
            if f+df*spread>tail:
                return 1
        assert radius>A("1e-10")
        return step(center-radius/2,radius/2)+step(center+radius/2,radius/2)
    return sum(step(A(2*i+1)/32,A(1)/32) for i in range(16))


if __name__=="__main__":
    print("Midpoint tail",tail.str(14))
    total=0
    for i,(a,b) in enumerate(zip(verts,verts[1:]),1):
        count=segment(a,b)
        total+=count
        print("Segment",i,"cells",count,flush=True)
    print("Total",total)
