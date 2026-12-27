"""Independent check of bridge.json. Requires SymPy and Python-FLINT.

Build the polynomials by recurrence. Count roots on the two infinite
rays by Sturm's rule. Check finite cells by translated interval expansions
with a direct enclosure of the exponential remainder in each cell.
"""
import json
from pathlib import Path
from math import factorial
from fractions import Fraction as Q
import sympy as sp
from flint import arb, arb_poly, ctx

ctx.prec=320
MODES={'lines':-2150,'energy':6,'excess':1200,'defects':14300}
def ensure(b,*meta):
    if not b:raise ArithmeticError(meta)

def polynomials(z):
    x=sp.Symbol("x")
    zero=sp.Poly(0,x,domain=sp.QQ)
    last,cur=zero,zero+1
    P,H=zero,zero
    for j,c in enumerate(z):
        P+=c*cur
        H+=(-1)**j*c*cur
        last,cur=cur,((2*j+8-x)*cur-j*last).mul_ground(sp.Rational(1,j+8))
    return P,H

def num(x):
    return arb(int(x.numerator))/int(x.denominator)

def exponential_bound(b,p,u,l,r):
    """Enclose b(t)+sum p_i(t)*exp(u_i(t)) below on [l,r].
    Each exponent is given by (constant, linear coefficient)."""
    mid=num((l+r)/2)
    rad=num((r-l)/2)
    t=arb_poly([mid,rad])
    poly=b(t)
    err=arb(0)
    order=25
    for h,(a,k) in zip(p,u):
        h=h(t)*(a+k*mid).exp()
        v=k*rad
        err+=sum(abs(c) for c in h.coeffs())*abs(v).exp()*abs(v)**order/factorial(order)
        prod=arb(1)
        terms=[prod]
        for j in range(1,order):
            prod*=v/j
            terms.append(prod)
        poly+=h*arb_poly(terms)
    return poly[0]-sum(abs(v) for v in poly.coeffs()[1:])-err

def count(b,p,u,l,r,depth=0):
    v=exponential_bound(b,p,u,l,r)
    if v>0:return 1
    ensure(depth<45,l,r,v)
    mid=(l+r)/2
    return count(b,p,u,l,mid,depth+1)+count(b,p,u,mid,r,depth+1)

def check(mode,w):
    ensure(len(w['w'])==7 and all(type(j)==int for j in w['z']+w['w']))
    P,H=polynomials(w['z'])
    cut=sp.Rational(32) if w['w'][-2] else sp.Rational(64,3)
    ensure(P.eval(cut)<0 and P.count_roots(cut,sp.oo)==0)
    ensure(H.eval(0)>0 and H.count_roots(0,sp.oo)==0)
    print(mode,'two strict ray tests pass',flush=True)
    F=arb_poly([num(a)/2**36 for a in P.all_coeffs()[::-1]])
    ex=arb(int(H.eval(0)))/2**36
    def line(s):return 2*arb(-2*s).exp()*F(4*s)
    u2,u4,u6,p1,p3,rho,lam=[arb(i)/2**46 for i in w['w']]
    ensure(u2>=0 and u4>=0 and u6>=0 and rho>=0)
    T=arb_poly([0,1])
    o=arb_poly([1])
    x=T*Qarb(1,4)
    # Explicit monomial expansions from the normalized Gegenbauer formulas.
    s=x*x
    v=u2*(16*s-1)*Qarb(1,15)+u4*(120*s*s-36*s+1)*Qarb(1,85)
    v+=u6*(704*s**3-440*s**2+60*s-1)*Qarb(1,323)
    A=lam
    B=line(4)+u2+u4+u6-lam-rho
    C=F(0)-(arb.pi()/2)**8*ex/16+65535*rho
    if mode=='lines':B-=1
    weight={'energy':1,'defects':1000}.get(mode,0)
    A-=arb(weight)/3072
    B+=2160*arb(weight)/3072
    ensure(A<0 and C-B**2/(4*A)<MODES[mode],mode,A,B,C,C-B**2/(4*A))
    print(mode,'quadratic upper bound',(C-B**2/(4*A)).str(17),flush=True)
    for t,U in [(2,line(12)/2),(0,(16*line(8)-rho)/240),(1,(line(6)+36*line(10)-rho)/72)]:
        ensure(v(t)+U<lam,mode,'special',t,v(t)+U-lam)
    lo,hi=Q(0),Q(4,3)
    fminus=F(32-8*T)
    fplus=F(32+8*T)
    n=0
    if rho>0:
        n+=count(o*rho,[-2*fminus],[(-16,4)],lo,hi)
    y=3*(T-1)
    price=p1*y+p3*y**3
    base=lam-v-weight*s*(s-Qarb(1,16))*(s-Qarb(1,4))
    for m in range(1,16):
        limit=lo if m==1 else Q(2,3)
        cuts={limit,Q(1),hi}
        if mode=='defects':
            cuts.update(q for q in (Q(4,25),Q(1,2),Q(21,25),Q(29,25)) if q>limit)
        cs=sorted(cuts)
        for l,r in zip(cs,cs[1:]):
            b=base-price*(m-1)+rho/(2*m)
            if mode=='defects':
                m0=(l+r)/2
                d=T-round(m0)
                if m0<round(m0):d=-d
                b-=d
                if abs(m0-round(m0))>Q(4,25):b-=d-Qarb(4,25)
            if mode=='excess' and l>=1:
                b-=T**2*(T**2-1)*(8-T**2)*Qarb(1,48)
            n+=count(b,[-fminus*Qarb(1,m),-fplus],[(-16,4),(-16,-4)],l,r)
    print(mode,'finite interval passes on',n,'pieces',flush=True)

def Qarb(n,k):return arb(n)/k

if __name__=="__main__":
    import sys
    p=Path(__file__).with_name('bridge.json')
    data=json.loads(p.read_text())
    for name in (sys.argv[1:] or MODES):check(name,data[name])
