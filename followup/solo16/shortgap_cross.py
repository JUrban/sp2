"""Independent SymPy audit of the main numerical comparisons for shortgap.md."""
from pathlib import Path
import json
import sympy as sp

Q=sp.Rational
x=sp.Symbol("x")
def check(value):
    if not value: raise ArithmeticError(value)

def fourier():
    z=json.loads(Path(__file__).with_name('shortgap.json').read_text())
    check(len(z)==46 and all(type(v) is int for v in z))
    p=sp.Poly(0,x,domain=sp.QQ)
    h=p
    for j,c in enumerate(z):
        a=sp.Poly(sp.assoc_laguerre(j,7,x),x).mul_ground(Q(c,sp.binomial(j+7,j)))
        p+=a
        h+=(-1)**j*a
    tail=Q(5999,250)
    check(h.eval(0)>0 and h.count_roots(0,sp.oo)==0)
    check(p.eval(tail)<0 and p.count_roots(tail,sp.oo)==0)
    check(p.eval(16)>0 and p.eval(0)>0)
    e=Q(29809579,10**4)
    check(e<sum(8**j/sp.factorial(j) for j in range(40)))
    bound=((Q(314159265,200000000))**8*h.eval(0)/16-p.eval(0))*e/p.eval(16)
    check(bound>4286)
    print("Both Sturm tests pass. Contact lower estimate",sp.floor(bound*1000),"/ 1000")

def dim():
    d=x*x*(x*x-Q(1,16))*(x*x-Q(1,4))
    prod=1730*1729
    for n in range(2,17):
        def g(j):
            if n==2:return sp.chebyshevt(j,x)
            t=sp.gegenbauer(j,Q(n-2,2),x)
            return t/t.subs(x,1)
        coeff=sp.Matrix(4,4,lambda i,j:g(2*j).expand().coeff(x,2*i)).inv()*sp.Matrix(
            [d.expand().coeff(x,2*i) for i in range(4)])
        check(min(coeff)>0)
        if n!=16:prod*=1730-sp.floor(d.subs(x,1)/(coeff[0]-Q(3,2000000)))
    limit=sp.factorial(16)*Q(1730,4)**16/prod
    check(limit<780**2)
    print("Independent dimension and determinant check, covolume below",sp.ceiling(sp.sqrt(limit)))

def growth():
    r=Q(57,256)/Q(255,11264)
    def K(m):return min(m-1,(m+Q(1188,35))/(2-Q(243,1190)-Q(1,1000)))
    def d(m):
        u=(Q(15,16)+Q(3,64)*K(m))/m+Q(1,10**6)-Q(5,768)
        v=Q(57,256)*r+Q(17,24)**2/Q(85,384)
        return (2144*Q(5,768)-Q(15,16)-Q(2220,10**6)-
                sp.sqrt(Q(126,5)*min(r*u,v)))*64/3
    k=1
    counts=[k]
    for _ in range(3):
        k=sp.ceiling(k+d(k)/2-K(k))
        counts.append(k)
    check(2144-sp.floor(53399/k)>=1730)
    print("Successive lower counts",counts)

if __name__=='__main__':
    fourier()
    dim()
    growth()
