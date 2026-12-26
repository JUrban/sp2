"""Independent symbolic arithmetic audit for the one-gap argument.

Uses Gegenbauer polynomials from SymPy, coefficient extraction by solving for
the expansion, and explicit comparisons for every possible neighborhood size.
"""
import sympy as sp

def audit():
    x,y,f=sp.symbols('x y f')
    Q=sp.Rational
    def check(v):
        if not v:raise ArithmeticError(v)
    def g(n,j):
        p=sp.gegenbauer(j,Q(n-2,2),x)
        return p/p.subs(x,1)
    def expand(p):
        return sp.Matrix(4,4,lambda i,j:g(16,2*j).expand().coeff(x,2*i)).inv()*sp.Matrix(
            [p.expand().coeff(x,j) for j in range(0,7,2)])
    q=x*x*(x*x-Q(1,16))
    D=q*(x*x-Q(1,4))
    a=expand(D)
    b=expand(q)
    check(list(a)==[Q(1,3072),Q(255,11264),Q(85,384),Q(323,704)])
    check(list(b)==[Q(5,768),Q(57,256),Q(17,24),0])
    check(g(16,2)==(16*x**2-1)/15)
    p=q.subs(x,1)
    w=q.subs(x,Q(1,2))
    link=Q(243,1190)-Q(189,10)*g(15,3)-Q(1296,85)*g(15,4)
    check([link.subs(x,t) for t in [-1,-Q(1,3),0,Q(1,3),1]]==[
        Q(27,7),0,0,1,-Q(1188,35)])
    print('Gegenbauer expansions, coefficients, and link polynomial verified')
    l=2144+y
    e2,e1=sp.symbols('e2 e1')
    r=max(b[i]/a[i] for i in [1,2])
    z=2144*(D.subs(x,1)-2144*a[0])+f/4096
    U=sp.solve(p*l+w*e2-f/1024-b[0]*l*l-r*z,e2)[0]
    T=sp.solve(16*l+4*U+e1+f-l*l,e1)[0]
    occ=1+l+f/2+T/72+(l*(l-1)-f-U-T)/240
    check((occ-(Q(50876653,1275)+Q(46157,1296)*y+Q(41,5184)*y**2
                +Q(78827,163200)*f)).expand()==0)
    check(occ.subs({f:53100,y:0})>65536 and occ.subs({f:0,y:0})>2**15)
    z=z.subs(f,53100)
    check(z==Q(74129,3072))
    print('Class count and ordered-pair threshold verified')
    # Test all m, without iterating the thresholds of the table.
    # An upper bound 231 follows since f >= m(m+1).
    def mean_gt(m,t):
        k=min(m-1,(m-link.subs(x,1))/(2-link.subs(x,0)-Q(1296,85)*g(15,4).subs(x,0)))
        v=min(sum(b[i]*b[i]/a[i] for i in [1,2]),r*((p+w*k)/m-b[0]))
        h=b[0]*2144-p-w*t
        return h>0 and h*h>v*z
    for m in range(1,232):
        if m*(m+1)>=53100:continue
        if mean_gt(m,2*(m+Q(1188,35))/(2-Q(243,1190))):continue
        # A largest full degree x among F-neighbors of z
        dx=max(d for d in range(0,421,2) if mean_gt(m,d-1))
        P=53099//m
        if P<m+dx//2:continue
        I=2*m-P
        check(I>0 and mean_gt(I,2*m-dx))
    print('All minimum fractional degrees excluded')

if __name__=='__main__':audit()
