"""Integer-only check of the discrete-distance 16D density certificate.

Run with ordinary Python 3, no dependencies. The analytic argument is in even.md.
"""
from pathlib import Path
from math import comb, factorial
import json
import sys

def need(ok,*where):
    if not ok: raise ArithmeticError(where)

def polynomials(z):
    """Laguerre polynomials of index 7, normalized at 0. Scale both by (8)_d."""
    d=len(z)-1
    def make(q):
        return [(-1)**i*(factorial(7+d)//factorial(7+i))*
                sum(comb(j,i)*q[j] for j in range(i,d+1)) for i in range(d+1)]
    return make(z),make([(-1)**i*x for i,x in enumerate(z)])

def positive_ray(p):
    """Prove p >= 0 on [0,infinity] after x=64u/(1-u) and clearing (1-u)^d."""
    d=len(p)-1
    b=[v*(64**i)*factorial(i)*factorial(d-i) for i,v in enumerate(p)]
    stack=[(b,0)]
    depth=leaves=0
    while stack:
        b,k=stack.pop()
        if min(b)>=0:
            leaves+=1
            depth=max(depth,k)
            continue
        need(k<90 and b[0]>=0 and b[-1]>=0,'frequency sign',k)
        # Half subdivision. At level j the sums stand for 2^j times
        # the averaged coefficients. Raise both children to scale 2^d.
        lo,hi=[],[]
        for j in range(d+1):
            lo.append(b[0]<<(d-j))
            hi.append(b[-1]<<(d-j))
            b=[x+y for x,y in zip(b,b[1:])]
        stack.extend([(lo,k+1),(hi[::-1],k+1)])
    return leaves,depth

def evaluate(p,x):
    val=0
    for v in reversed(p):val=x*val+v
    return val

def check(w):
    s,z=w['s'],w['z']
    need(type(s) is int and s>0 and z and all(type(a) is int for a in z))
    p,h=polynomials(z)
    need(p[0]>0 and h[0]>0)
    print('Degree',len(z)-1,'scale',s)
    print('Frequency ray PASS, leaves and depth',positive_ray(h))
    cut=256
    for m in range(2,cut):
        need(evaluate(p,2*s*m)<=0,'physical shell',2*m)
    # Test all Taylor coefficients at the first untested argument.
    for i in range(len(p)):
        need(evaluate([comb(j,i)*p[j] for j in range(i,len(p))],2*s*cut)<=0,'tail',i)
    print('Physical shells 4,6,...,510 and continuous tail from 512 PASS')
    # Machin's identity, alternating series. Verify pi > 3.1415926.
    from fractions import Fraction as Q
    def atan(k,n):return sum(Q((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(n))
    low=Q(31415926,10**7)
    need(16*atan(5,6)-4*atan(239,3)>low)
    bound=Q(p[0],h[0])*(s/(2*low))**8
    need(255*bound**2<1,'integer determinant threshold')
    root=Q(evaluate(p,2*s),p[0])
    exp_lower=sum(Q(s**j,factorial(j)) for j in range(32))
    need(0<32*root<exp_lower,'norm-two weight')
    print('PASS 0 < f(sqrt(2))/f(0) < 1/32')
    print('Number density <',-((-bound*10**12)//1),'/ 10^12')
    print('PASS 255 times squared bound < 1')
    return bound

if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('even.json')
    check(json.loads(path.read_text()))
