"""Exact integer and rational check for the four joint tests. Standard Python."""
from math import comb, factorial as fac, gcd
from fractions import Fraction as Q
import json
from pathlib import Path
from even_check import need, polynomials, positive_ray, evaluate
from angle_check import add, lin, sq, Y, D

GOALS={'lines':-2150,'energy':6,'defects':14400,'excess':1250}
LIMIT=Q(4,3)

def mul(a,b):
    v=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                v[i+j]+=x*y
    return v

def affine(p,a,b):
    # p(a+bt)
    return [b**i*sum(p[j]*comb(j,i)*a**(j-i) for j in range(i,len(p))) for i in range(len(p))]

def common(a,b):
    return a*b//gcd(a,b)

def asints(p):
    d=1
    for v in p:d=common(d,v.denominator)
    return [v.numerator*(d//v.denominator) for v in p]

def partition(p,l,r):
    # Bernstein vector on [l,r], up to a common positive multiplier.
    a=asints(p)
    d=len(a)-1
    q=common(l.denominator,r.denominator)
    h=int(q*l)
    k=int(q*r)-h
    a=affine([x*q**(d-i) for i,x in enumerate(a)],h,k)
    b=[sum(comb(i,j)*a[j]*fac(j)*fac(d-j) for j in range(i+1)) for i in range(d+1)]
    stack=[(b,l,r,0)]
    count=0
    while stack:
        b,u,v,level=stack.pop()
        if min(b)>=0:
            count+=1
            continue
        need(level<=50 and min(b[0],b[-1])>=0, 'interval failure',u,v,
            float(evaluate(p,u)),float(evaluate(p,v)))
        low,high=[],[]
        for j in range(d+1):
            low.append(b[0]<<(d-j))
            high.append(b[-1]<<(d-j))
            b=[x+y for x,y in zip(b,b[1:])]
        mid=(u+v)*Q(1,2)
        stack.extend([(low,u,mid,level+1),(high[::-1],mid,v,level+1)])
    return count

def negexp(x):
    # Rational enclosure of exp(-x) by consecutive Maclaurin bounds.
    low=sum(Q((-x)**i,fac(i)) for i in range(150))
    return low,low+Q(x**150,fac(150))

def atan(k,j):return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(j))
PI=Q(3141592653589793,10**15)
need(16*atan(5,14)-4*atan(239,5)>PI)

def cells(mode,m):
    left=0 if m==1 else Q(2,3)
    if mode=='defects':
        e=Q(4,25)
        for a,b,c,d in [
            (0,e,0,1),(e,Q(1,2),-e,2),
            (Q(1,2),1-e,2-e,-2),(1-e,1,1,-1),
            (1,1+e,-1,1),(1+e,LIMIT,-2-e,2)]:
            if b>left:yield max(a,left),b,add((1000,sq(D)),(1,[c,d]))
    elif mode=='excess':
        yield left,1,[0]
        yield 1,LIMIT,[Q(x,48) for x in [0,0,-8,0,9,0,-1]]
    else:yield left,LIMIT,sq(D) if mode=='energy' else [0]

def check(mode,w):
    z,v=w['z'],w['w']
    need(all(type(j) is int for j in z+v) and len(v)==7 and z)
    d=len(z)-1
    p,h=polynomials(z)
    den=2**36*(fac(7+d)//fac(7))
    need(h[0]>0)
    rho,lam=[Q(x,2**46) for x in v[-2:]]
    need(min(v[:3])>=0 and rho>=0)
    p0=Q(32) if rho else Q(64,3)
    ray=positive_ray(h)
    tail=positive_ray(asints(affine([-x for x in p],p0,1)))
    def H(a):
        return max(2*e*evaluate(p,4*a)/den for e in negexp(2*a))
    c=Q(p[0],den)-Q(h[0],16*den)*(PI/2)**8
    u=[Q(x,2**46) for x in v[:3]]
    zeta={'lines':0,'energy':1,'defects':1000,'excess':0}[mode]
    # The upper bound on the objective is A*l^2+B*l+C.
    A=lam-Q(zeta,3072)
    B=H(4)+sum(u)-lam-rho+Q(zeta*2160,3072)-(mode=='lines')
    C=c+65535*rho
    need(A<0)
    mx=C-B**2/(4*A)
    need(mx<GOALS[mode],mode,'total',float(mx))
    V=add(*zip(u,Y[2::2]))
    need(evaluate(V,0)+H(8)/15-rho/240<lam,'orthogonal')
    need(evaluate(V,1)+(H(6)-rho)/72+H(10)/2<lam,'unit')
    need(evaluate(V,2)+H(12)/2<lam,'contact')
    # For 0 <= t <= 4/3, H(8+2t) is nonpositive.
    # For H(8-2t) take both endpoints of the exponential enclosure when needed.
    r,s=negexp(16)
    need(r>0)
    minus=[r*Q((-4)**j,fac(j)) for j in range(50)]
    plus=[r*Q(4**j,fac(j)) for j in range(49)]
    high=[s*Q(4**j,fac(j)) for j in range(49)]
    need(4*LIMIT<25)
    high[0]+=s*2*(4*LIMIT)**49/fac(49)
    long=mul(affine(p,32,8),minus)
    short=[mul(affine(p,32,-8),e) for e in ([plus,high] if rho else [plus])]
    # The polynomials above include neither the factor 2 nor the denominator.
    count=0
    if rho:
        for F in short:
            count+=partition(add((1,[rho]),(Q(-2,den),F)),0,LIMIT)
    b,g=[Q(x,2**46) for x in v[3:5]]
    price=affine([0,b,0,g],-3,3)
    for m in range(1,16):
        for F in short:
            common_part=add((1,lin(lam+rho/(2*m))),(-1,V),
                (Q(-1,den),long),(Q(-1,den*m),F),(1-m,price))
            for l,r,target in cells(mode,m):
                count+=partition(add((1,common_part),(-1,target)),l,r)
    print(mode,'d',d,'frequency',ray,'physical',tail,'finite pieces',count)
    print('Strict upper bound in millionths',-((-mx*10**6)//1),'goal',GOALS[mode])

def run(p):
    data=json.loads(Path(p).read_text())
    for name in GOALS:
        check(name,data[name])

if __name__=="__main__":
    import sys
    run(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('bridge.json'))
