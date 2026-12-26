"""Exact signs for a quantitative four-dimensional union bound."""
from verify import Q,ctx,certify,pi_lo,pi_hi,pi_bounds
from pathlib import Path
from fractions import Fraction
from math import comb
from itertools import product
from functools import reduce
from operator import mul
import sys
import json

ETA = Q(1,10**6)

def read(path):
    data=json.loads(Path(path).read_text(),parse_float=lambda x:Q(str(Fraction(x))))
    return tuple(data[k] for k in ("B","G","P","eps","multipliers","shape"))+(data.get("order",1),)

def poly(coeffs,x):
    return sum(a*x**i for i,a in enumerate(coeffs))


def angular_derivative(A,B,P,eps):
    y,=ctx.get(("y",)).gens()
    q=y*y
    N=15
    J=0
    for i in range(N+1):
        J+=Q(16*comb(i+2,2),27*3**i)*sum(Q(comb(i,j),2*j+5)*(-2*q)**j for j in range(i+1))
    tail=Q(32*comb(N+3,2),5*27*3**(N+1))
    pd=3*poly([a*i for i,a in enumerate(P) if i],3*q-2)
    a=y**5*(6*A/pi_hi**2*(J-tail)-pd+eps)-9*B/(2*pi_lo)
    b=y**5*(pd+eps-6*A/pi_lo**2*(J+tail))+9*B/(2*pi_hi)
    certify("angular lower",a,(Q(57735,10**5),1))
    certify("angular upper",b,(Q(57735,10**5),1))


def radial(A,B,G):
    # Li's two scalar envelopes, Table 1 in cells.tex
    B5=[Q(x,10**9) for x in [1996757371,-5881424652,10477724564,-12098329221,7966171489,-2213187893]]
    W5=[Q(x,10**9) for x in [10**9,-1121348973,1083754507,-918558174,550106300,-154694820]]
    x,=ctx.get(("x",)).gens()
    h=Q(414214,10**6)
    assert (1+h)**2>=2
    certify("B5",2-(1+x)**3*poly(B5,x),(0,1))
    certify("W5",1-(1+x)*(1+h*x)**3*poly(W5,x*(2+x)),(0,h))
    y,z=ctx.get(("y","z")).gens()
    q=y*y
    s=q*(1-z*z)
    den=poly(W5,s)*(1-s)**3
    g=sum(poly(p,3*q-2)*s**i for i,p in enumerate(G))
    J=sum(a*comb(n,i)*q**(n-i)*s**i/(i+1)*sum(Q((-1)**l*comb(i+1,l),2*n-2*i+3+2*l) for l in range(i+2)) for n,a in enumerate(B5) for i in range(n+1))
    # The polynomial is concave in pi once g is nonnegative.
    certify("G",g-ETA,(Q(57735,10**5),1),(0,1))
    for p in (pi_lo,pi_hi):
        f=(6*A*J-p*p*g)*s*y**3*z**3+3*B*p*(den-z**3)
        f1=f/(1-z)
        assert f1*(1-z)==f
        certify("radial",f1,(Q(57735,10**5),1),(0,1))


def integrated(G,P,eps,values,shape,order):
    assert order in (1,2)
    s,m,t,r=xs=ctx.get(("s","m","t","r")).gens()
    def avg(polynomial):
        coeffs={}
        for n,a in enumerate(polynomial):
            for j in range(n+1):
                for k in range(n-j+1):
                    i=n-j-k
                    moment=sum(Q((-1)**l*comb(j,l),2*(k+l)+1) for l in range(j+1))
                    coeffs[(0,i,j,k)]=a*comb(j+k,k)*moment/(n+1)
        return s.context().from_dict(coeffs).compose(s,2*m-1,(3*t-1)/2,1-6*r/5)
    score=avg(P)+sum(s**(i+1)*avg(p) for i,p in enumerate(G))
    score=score-score(0,0,0,0)-eps*(m/3+t/6+r/15)
    x,=ctx.get(("x",)).gens()
    certify("two and three sites",score.compose(0*x,x,1+0*x,0*x)-ETA*(1+x),(0,1))
    b,c,d=(4+2*m)/3,(3+t)/2,2-2*r/5
    def chord(a,x,n,p):
        assert n*p*p>=1 and p>0
        u=Q(n,2)*((2-a)*(1-p)+(x-(2-Q(2,n))))
        return Q(n,2)*sum(u**k for k in range(order+1))
    d1=(2-(2-b)-chord(b,1+s,2,Q(708,1000))*(4*b-4-b*(1+s)))*s-(2-b)*m
    d2=(2-2*(2-c)-chord(c,b,3,Q(578,1000))*(4*c-4-c*b))*(s+m)-2*(2-c)*t
    d3=(2-3*(2-d)-chord(d,c,4,Q(1,2))*(4*d-4-d*c))*(s+m+t)-3*(2-d)*(1-r)
    sl1=3*m-(2+m)*s
    sl2=4*t-(3+t)*m
    sl3=5*(1-r)-(5-r)*t
    assert len(shape)==6 and shape[0][0]==0 and shape[1][:2]==[0,0] and shape[2][:3]==[0,0,0]
    assert all(v>=0 for v in values)
    values=iter(values)
    for dims,delta in zip(shape,[d1,d2,d3,sl1,sl2,sl3]):
        assert len(dims)==4 and min(dims)>=0
        p=0
        for indices in product(*(range(1+n) for n in dims)):
            p+=next(values)*reduce(mul,(comb(n,i)*v**i*(1-v)**(n-i) for n,i,v in zip(dims,indices,xs)))
        score-=p*delta
    assert next(values,None) is None
    score-=ETA*(s+m+t+r)
    certify("all flag coefficients",score,*[(0,1)]*4)


if __name__=="__main__":
    pi_bounds()
    B,G,P,eps,values,shape,order=read(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name("certificate.json"))
    assert B>Q(1,6) and eps>0
    assert Q(57735,10**5)**2 < Q(1,3)
    if len(sys.argv)==1:
        assert B==Q(181,1000) and order==2
    A=8+24*B
    assert A<(1-ETA)*2*pi_lo**2
    angular_derivative(A,B,P,eps)
    radial(A,B,G)
    integrated(G,P,eps,values,shape,order)
    print("B",B,"flag margin",ETA)
