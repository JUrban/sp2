"""Independent integer interval replay of the finite binary proof.
Only the Python standard library is needed. No Arb or imported proof code.
"""
from functools import lru_cache as memo
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt
from collections import defaultdict

S=10**22

def hi(n,d):return -((-n)//d)

class I:
    __slots__=("l","u")
    def __init__(self,l,u):
        assert l<=u
        self.l=l
        self.u=u
    def __add__(self,b):
        b=pt(b)
        return I(self.l+b.l,self.u+b.u)
    __radd__=__add__
    def __sub__(self,b):
        b=pt(b)
        return I(self.l-b.u,self.u-b.l)
    def __rsub__(self,b):return pt(b)-self
    def __mul__(self,b):
        b=pt(b)
        z=[x*y for x in (self.l,self.u) for y in (b.l,b.u)]
        return I(min(z)//S,hi(max(z),S))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=pt(b)
        assert b.l>0
        return self*I(S*S//b.u,hi(S*S,b.l))
    def __rtruediv__(self,b):return pt(b)/self
    def __lt__(self,b):return self.u<pt(b).l
    def __gt__(self,b):return self.l>pt(b).u
    def pos(self):return I(max(0,self.l),max(0,self.u))

def pt(x):
    if isinstance(x,I):return x
    assert isinstance(x,(int,Q))
    return I(x.numerator*S//x.denominator,hi(x.numerator*S,x.denominator))

def sqr(x):
    x=pt(x)
    assert x.l>=0
    return I(isqrt(x.l*S),isqrt(x.u*S)+1)

def atan(x):
    # Evaluate by powers and directed division, through degree 61 with a
    # nonpositive remainder bounded in magnitude by the next term.
    assert 0<=x.l<=x.u<=S//2
    s,t=0,0
    a,b=x.l,x.u
    for m in range(1,63,2):
        if m%4==1:
            s+=a//m
            t+=hi(b,m)
        else:
            s-=hi(b,m)
            t-=a//m
        a=a*x.l*x.l//(S*S)
        b=hi(b*x.u*x.u,S*S)
    return I(s-hi(b,63),t)

pi=16*atan(pt(Q(1,5)))-4*atan(pt(Q(1,239)))
assert pi>Q("3.14159265358979") and pi<Q("3.14159265358980")

@memo(None)
def cosinv(n):
    if n>=S:return pt(0)
    if n<=-S:return pi
    if n<0:return pi-cosinv(-n)
    z=I(n,n)
    return 4*atan(sqr(1-z)/(sqr(2)+sqr(1+z)))

def angle(z):return I(cosinv(z.u).l,cosinv(z.l).u)

@memo(None)
def gap(x,y,h):return angle((pt(x)+y-h)/(2*sqr(pt(x)*y)))

@memo(None)
def sep(x,y,h):
    vals=[gap(a,b,h) for a,b in product(x,y)]
    return I(min(z.l for z in vals),min(z.u for z in vals))

def cells(test,*ranges):
    q=[ranges]
    n=0
    while q:
        b=q.pop()
        if test(*b):
            n+=1
            continue
        d,j=max((u-l,j) for j,(l,u) in enumerate(b))
        assert d>Q(1,2**20),(test,b)
        l,u=b[j]
        m=(l+u)/2
        q.extend([b[:j]+(t,)+b[j+1:] for t in ((l,m),(m,u))])
    return n

# Squared radii and squared distance constants
d=Q(9,25)
H=Q(1,2)
T=Q(5,4)
C=Q(36,25)
P=Q(51,50)
K=Q(32,25)
F=Q(8,5)
B=d-1/pi
one=Q(1)

def masks():
    out=defaultdict(set)
    # Distinguish the equal label case from positive Hamming distance.
    ht=[Q(8-k.bit_count(),4) if k else one for k in range(128)]
    for q,r in product(range(1,128),repeat=2):
        if q==r or max(ht[q],ht[r],ht[q^r])>1:continue
        row=out[(ht[q],ht[r],ht[q^r])]
        for s in range(128):
            row.add((ht[s],ht[q^s],ht[r^s],s==0))
    assert set(out)==set(permutations((H,one,one)))|set(permutations((Q(3,4),Q(3,4),one)))|{(one,one,one)}
    return out

@memo(None)
def radius(x,y,z):
    return x*y*z/(2*(x*y+y*z+z*x)-x*x-y*y-z*z)

@memo(None)
def f(x,r):
    return pt(0) if x>=4*r else angle(sqr(x/(4*r)))

@memo(None)
def cost(x,r=d):
    if x>=4*r:return pt(0)
    return (d*f(x,r)-sqr(x*(4*r-x))/4)/B

def charges():
    assert radius(one,T,T)==Q(25,64)
    assert cost(one,radius(one,T,T))<Q("1.06")
    assert cost(T)<Q(".288")
    assert gap(C,C,H)>Q(".59")
    assert gap(T,2,T)>Q(".88")
    assert sep((T,C),(C,Q(2)),H)>H
    assert f(C,H)>H
    for x,y in [(P,T),(one,K)]:
        assert 2*(cost(x,radius(x,y,T))+cost(y)+cost(T))<pi
    for lo,up,c,bonus in [(C,Q(2),T,0),(T,C,F,0),(T,C,C,Q(".111"))]:
        def test(x,y):
            return cost(x[0],radius(x[0],y[0],c))+cost(y[0])<gap(x[1],y[1],c)+bonus
        print("charge",lo,c,cells(test,(one,T),(lo,up)))

def multiplicity(rows):
    # The critical projections and circumradius
    u=Q(".633")**2
    v=Q(".715")**2
    w=Q(".75")**2
    assert radius(P,K,K)<u
    def box(b):return I(pt(b[0]).l,pt(b[1]).u)
    def crit(a,b,c):
        x,y,z=map(box,(a,b,c))
        t=(x+y-z)/(2*sqr(x*y))
        j=sqr(y/C)
        p=sqr(x)*(j*t+sqr((1-j*j)*(1-t*t)))
        return p>sqr(u) and x+d-2*sqr(d)*p<v
    print("critical projections",cells(crit,(one,P),(T,K),(T,K)),cells(crit,(T,K),(T,K),(one,P)))

    def maxrad(x):return T*(1-sqr(2*x))+x
    assert maxrad(d)<w and maxrad(u)>v
    def adjacent(X):
        M=maxrad(X[0])
        return all(gap(X[1],d,a)+gap(M,d,b)+gap(d,d,c)>3*pi/2 for a,b,c in rows)
    def split(X,Y):
        return gap(X[1],d,H)+gap(Y[1],d,H)>gap(X[0],Y[0],T)
    print("one companion",cells(adjacent,(d,H)),cells(split,(d,H),(d,w)))

    def impossible(points,metric,paired=False):
        for rest in permutations(range(1,len(points))):
            i=0
            total=pt(0)
            for k in rest+(0,):
                p,x=points[i]
                q,y=points[k]
                g=gap(x,y,metric[p][q])
                if paired and p==q and g.l<(pi/2).l:
                    g=pi/2
                total+=g
                i=k
            assert total>2*pi
    cases=0
    for (a,b,c),others in rows.items():
        tab=[[1,a,b],[a,1,c],[b,c,1]]
        for k in [2,3]:
            points=[(i,H if i<k else d) for i in range(3)]+[(i,w) for i in range(k)]
            impossible(points,tab,True)
        for t,h,j,eq in others:
            if t!=T:continue
            tab2=[[1,a,b,t],[a,1,c,h],[b,c,1,j],[t,h,j,1]]
            points=[(0,u),(3,v),(3,v)]
            if h>=H:points.append((1,H))
            if j>=H:points.append((2,H))
            assert len(points)>=4
            impossible(points,tab2)
            cases+=1
    print("multiple companions and",cases,"critical apex cases")

def conflicts(rows):
    exc=Q("1.38")
    assert cost(exc)<Q(".05")
    assert 2*Q(".399")+gap(C,C,2)>f(H,d)+f(one,d)
    assert 2*f(T,H)<Q("1.388") and f(T,H)+f(one,H)<Q("1.539")
    steps=96
    start=Q(5,18)
    step=(d-start)/steps
    for (a,b,c),others in sorted(rows.items()):
        if a>b:continue
        n=0
        for t,i,j,eq in others:
            if t<H or t>T: continue
            def empty(X,Y,Z):
                return sep(X,Z,i)+sep(Y,Z,j)>f(X[0],d)+f(Y[0],d)
            n+=cells(empty,(a,C),(b,C),(t,exc if eq and a==H else C))
        for t in (a,b):
            assert sep((t,C),(one,T),t)>Q(".55")
            for z in (T-t,t):
                assert sep((t,C),(T,C),z)>Q(".399")
        def test(X,Y):
            theta=sep(X,Y,c)
            if theta>f(X[0],d)+f(Y[0],d):return True
            used=pt(Q(".1") if a==H else 0)
            for J,l in [(X,a),(Y,b)]:
                used+=(Q("1.06")-sep(J,(one,T),l)).pos()
            remaining=B*(theta-used)
            if not remaining>0:return False
            loss=pt(0)
            for i in range(1,steps+1):
                t=start+i*step
                loss+=(f(X[0],t)+f(Y[0],t)-theta).pos()
            return loss*step<remaining
        print("negative",a,b,c,n,cells(test,(a,C),(b,C)))
if __name__=="__main__":
    assert __debug__
    charges()
    data=masks()
    multiplicity(data)
    conflicts(data)
