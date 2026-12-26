"""Directed proof of angular inequalities with continuous negative triples."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"hybrid"/"binary"))
from common import *
from conflicts import phi,incursion,empty,exception,M,first,step
from multiplicity import cyclic,u,v,w,d

SUM=Q(5,2)
PAIR=Q(3,2)
CUT=Q(7,10)
LOW=Q(1,4)
ACTIVE=Q(561,500)

def orders(n=32):
    # Round two lower bounds down and compute the third.
    for i in range(n):
        for j in range(max(0,n-i-2),n):
            a=H+Q(i,2*n)
            b=H+Q(j,2*n)
            c=max(H,SUM-(a+b+Q(1,n)))
            yield a,b,c

def one(a,b,c):
    def predicate(box):
        x,X=box
        s=A(T)*(1-root(2*x))+x
        if not s>=X:return False
        ang=acos((s+d-a)/(2*(s*d).sqrt()))
        return pi/2+ang+gap(X,d,b)+gap(d,d,c)>2*pi
    return predicate

def supports(n):
    count=0
    for a,b,c in orders(n):
        nodes=prove(((d,H),),one(a,b,c),limit=14)
        count+=nodes[0]
        for k in (2,3):
            radii=(H,w)*k+(d,)*(3-k)
            mat=((O,a,b),(a,O,c),(b,c,O))
            square=[[mat[i//2][l//2] for l in range(len(radii))] for i in range(len(radii))]
            cyclic(radii,square,[(2*i,2*i+1) for i in range(k)])
    print("first-kind supports",n,count)

def apex(n):
    cyclic([u,v,v,H],[[0,T,T,H],[T,0,O,T],[T,O,0,T],[H,T,T,0]])
    for i,j in product(range(n),repeat=2):
        a,b=H+Q(i,2*n),O-Q(i+1,2*n)
        l,m=H+Q(j,2*n),O-Q(j+1,2*n)
        cyclic([u,v,v,H,H],[[0,T,T,a,b],[T,0,O,l,m],[T,O,0,l,m],
                            [a,l,l,0,H],[b,m,m,H,0]])
    print("apex",n)

def general(x,y,t,l):
    X,Y=x[1],y[1]
    if X+Y<PAIR:return True
    b=max(H,ACTIVE-X,l[0])
    c=max(H,ACTIVE-Y,PAIR-l[1])
    return empty(b,c)(x,y,t)

def weak(x,y,t):
    X,Y=x[1],y[1]
    if X+Y<PAIR:return True
    return empty(T,max(LOW,ACTIVE-Y))(x,y,t)

def same(x,y,t,l):
    a=max(l[0],PAIR-y[1])
    b=max(H,PAIR-min(l[1],x[1]))
    if a>min(l[1],x[1]) or b>y[1]:return True
    return empty(a,b)(x,y,t)

def blocks():
    assert prove(((H,O),),lambda i:mingap(i[0],C,T,C,max(LOW,ACTIVE-i[1]))>Q(399,1000))
    assert mingap(H,C,O,T,H)>Q(11,20)
    assert gap(C,C,Q(2))+2*Q(399,1000)>2*phi(H)
    print("general",prove(((H,C),(H,C),(H,C),(H,O)),general))
    print("weak",prove(((H,C),(H,C),(T,C)),weak))
    print("same near",prove(((H,C),(H,C),(O,exception),(H,O)),same))
    print("same far",prove(((CUT,C),(CUT,C),(O,C),(CUT,O)),same))


def spending(n):
    total=0; height=0
    for a,b,c in orders(n):
        if a>b: continue
        def predicate(x,y):
            gamma=mingap(*x,*y,c)
            if gamma>phi(x[0])+phi(y[0]):return True
            free=gamma-incursion(x,a)-incursion(y,b)
            if a<CUT:free-=A(1)/10
            if not free>0:return False
            loss=A(0)
            for k in range(1,M+1):
                t=first+k*step
                loss+=A(0).max(phi(x[0],t)+phi(y[0],t)-gamma)
            return step*loss<B*free
        leaves,level=prove(((a,C),(b,C)),predicate,limit=24)
        total+=leaves
        height=max(height,level)
    print("spending",n,total,height)

if __name__=="__main__":
    assert __debug__
    blocks()
    apex(8)
    supports(64)
    spending(32)
