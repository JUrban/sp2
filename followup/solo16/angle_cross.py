"""Independent check of angle.tex using a short table and SymPy Sturm tests."""
from pathlib import Path
import json
import sympy as sp

Q=sp.Rational
x=sp.Symbol("x")
def need(ok):
    if not ok:raise ArithmeticError("comparison failed")

def strict(p,l,r):
    a=sp.Poly(p,x,domain=sp.QQ)
    need(a.eval(l)>0 and a.count_roots(l,r)==0)

def fourier():
    z=json.loads(Path(__file__).with_name('angle.json').read_text())
    need(len(z)==50 and all(type(y)==int for y in z))
    p=h=sp.Poly(0,x,domain=sp.QQ)
    for j,k in enumerate(z):
        f=sp.Poly(sp.assoc_laguerre(j,7,x)/sp.binomial(j+7,7),x,domain=sp.QQ)
        p+=k*f
        h+=(-1)**j*k*f
    strict(h,0,sp.oo)
    strict(-p,Q(119,5),sp.oo)
    e=sum(8**j/sp.factorial(j) for j in range(36))
    # A shorter lower estimate for pi than in the primary verifier.
    def atan(y,m):return sum((-1)**j*y**(2*j+1)/(2*j+1) for j in range(m))
    pi=16*atan(Q(1,5),10)-4*atan(Q(1,239),5)
    need(p.eval(16)>0 and e*((pi/2)**8*h.eval(0)/16-p.eval(0))>4256*p.eval(16))
    print("Both Sturm tests on rays and the contact threshold 4256 pass.")

def G(n,k):
    y=sp.gegenbauer(k,Q(n-2,2),x)
    return y/y.subs(x,1)
P=[G(16,k).expand() for k in range(0,7,2)]
U=sp.Matrix(4,4,lambda i,j:P[j].coeff(x,2*i)).inv()
def expand(f):
    return U*sp.Matrix([f.expand().coeff(x,2*i) for i in range(4)])
a=expand(x**2*(x**2-Q(1,16))*(x**2-Q(1,4)))

def counting():
    g=(x**2-4)*(31*x**4-186*x**2-45)/43200
    co=expand(g.subs(x,4*x))
    need(min(co)>=0 and co[0]==Q(383,43200))
    need([g.subs(x,i) for i in (0,1,2,4)]==[Q(1,240),Q(1,72),0,Q(983,720)])
    D=x**2*(x**2-1)*(x**2-4)/4096
    need(expand(D.subs(x,4*x))==a and min(a)>0)
    need(Q(45,64)==D.subs(x,4) and a[0]==Q(1,3072))
    t=Q(1,40)
    for m in range(16):
        lo,hi=(1-t,1+t) if m else (0,1-t)
        price=Q(1,2*m) if m else Q(1,2)
        slack=price-g
        extra=-(x-1)*(m-1)/10000 if m else 0
        strict(44*slack/100000+extra-D,lo,hi)
        strict(206*slack/100-int(m==0),lo,hi)
        strict(85*slack/10000-((x**3-x)/6)**2,lo,hi)
        strict(slack/4-(t*t if m else Q(1,9)),lo,hi)
    F=65535-x+x*g.subs(x,4)-x*x*co[0]
    Z=x*(2160-x)/3072+44*F/100000
    strict(-F.diff(x),2129,sp.oo)
    strict(-Z.diff(x),2129,sp.oo)
    need(F.subs(x,2129)<26128 and Z.subs(x,2129)<33 and Z.subs(x,2180)<0)
    need(26128*206<53900*100 and 26128*85<223*10000)
    print("Class, energy, error, and representation comparisons pass.")
    J=Q(243,1190)-Q(189,10)*G(15,3)-Q(1296,85)*G(15,4)
    need([J.subs(x,v) for v in [-1,-Q(1,3),0,Q(1,3),1]]==[Q(27,7),0,0,1,-Q(1188,35)])
    strict(J+Q(6,25)-Q(243,1190),-t/3,t/3)

def degree(j):
    k=-Q(j,10)
    L=x*x*(x*x-Q(41,160)**2)*(1+k*(x*x-Q(1,4)))
    b=expand(L)
    R=sum(b[i]**2/a[i]*P[i] for i in range(1,4))
    p=L.subs(x,1)
    q=L.subs(x,Q(1,2))
    r=R.subs(x,Q(1,2))
    strict(r-R,0,Q(41,160))
    need(R.subs(x,1)>r>0 and b[0]>0 and q>0)
    return (2129*b[0]-p)/q,33*r/q**2,33*(R.subs(x,1)-r)/q**2

def graph():
    for m,k,d in [(1,13,48),(26,26,194),(98,40,216),(180,40,220)]:
        A,H,J=degree(k)
        need(A>d and (A-d)**2>H+J/m)
    eta=Q(19,25)
    need(Q(1,40)*8<Q(1,3))
    # Growth from 1 to 26 to 98 uses just one neighborhood in each step.
    m=98
    v=108
    den=56*(m-1)+35*v+784/eta
    need(2*den>35*(v+28/eta))
    need(m*eta*(v+28/eta)**2>152*den)
    need(352*153<53900<=353*153)
    # No nonempty set of exceptional vertices can survive closure.
    for m in range(1,353):
        v=25 if m<26 else 97 if m<98 else 108 if m<180 else 110
        gap=m*(eta*v**2+21*v)/56
        if m<180:need(v>m-1 or gap>m*(m-1))
        else:need(306*m+gap-m*(m-1)>=53900)
    print("Growth 1, 26, 98, 153. Closure through 352 vertices passes.")

def spectral():
    # Bound each hinge deficit directly by a nonnegative quadratic on the ray.
    data=[(140,13,93),(165,13,121),(180,14,150),(190,15,183),(200,17,245),
          (210,25,402),(220,35,722),(225,39,941)]
    def val(t):return Q(4*(225-t),4+t)
    knots=[50]+[t for t,k,m in data]
    slopes=[(val(t)-val(s))/(t-s) for s,t in zip(knots,knots[1:])]+[0]
    low=225
    for i,(t,k,m) in enumerate(data):
        A,h,j=degree(k)
        need(A>t and slopes[i+1]>slopes[i])
        strict((m+(A-t)*x)**2-h*x*x-j*x,0,sp.oo)
        low-=(slopes[i+1]-slopes[i])*m
    need(low>196)
    y=expand(G(16,3)**2)
    need(y[0]==Q(1,800) and max(y[i]/a[i] for i in range(1,4))==Q(224,125))
    need(sp.expand(((4*x)**3-4*x)/6-Q(80,9)*G(16,3)-Q(10,9)*x)==0)
    need(Q(80,9)*(Q(2180,800)+sp.sqrt(33*Q(224,125)))+sp.sqrt(223)-10<98)
    print("Chord majorant > 196 and twice the spectral bound < 196.")

def frame():
    for c,drop,low in [(Q(0),0,97),(Q(9,5),352,21)]:
        h=expand(x**2-c*x**4)
        loss=0 if not drop else drop/(4*c)
        need(2129*h[0]-loss-sp.sqrt(33*sum(h[i]**2/a[i] for i in range(1,4)))>low)
    need(26128<16*97*21)
    # Squared size of the monic zonal projections is the reciprocal leading coefficient.
    j2=1/P[1].coeff(x,2)
    j4=1/P[2].coeff(x,4)
    need(Q(2129,144)-sp.sqrt(33*(j2/(25*a[1])+j4/a[2]))>33*j2/(2129*a[1]))
    print("Frame bounds 97 and 21 and the perfection inequality pass.")

if __name__=="__main__":
    fourier()
    counting()
    graph()
    spectral()
    frame()
    import angle_fourier
    from even_cross import audit
    need(angle_fourier.contacts==json.loads(Path(__file__).with_name('angle.json').read_text()))
    audit(dict(s=3,z=angle_fourier.even))
