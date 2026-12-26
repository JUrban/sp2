"""Directed real arithmetic shared by the half-grid layer certificate."""
from flint import fmpq as Q, arb as A, ctx
from functools import lru_cache
from itertools import product, permutations

ctx.prec=100
pi=A.pi()
D=Q(3,5)
B=A(D**2)-1/pi
H=Q(1,2)
T=Q(5,4)
C=Q(36,25)
F=Q(8,5)
P=Q(51,50)
G=Q(32,25)
Z=Q(0)
O=Q(1)

@lru_cache(None)
def root(x):
    return A(x).sqrt()

def acos(z):
    if z>=1:
        return A(0)
    if z<=-1:
        return pi
    return z.acos()

@lru_cache(None)
def cosine(x,y,c):
    return A(x+y-c)/(2*root(x*y))

@lru_cache(None)
def gap(x,y,c):
    """Angle needed given squares x,y of radii, c of gap."""
    return acos(cosine(x,y,c))

@lru_cache(None)
def mingap(x,X,y,Y,c):
    """Minimum angular gap, using both extremes of the radial intervals."""
    v=cosine(x,y,c)
    for i,j in [(X,y),(x,Y),(X,Y)]:
        v=v.max(cosine(i,j,c))
    return acos(v)

@lru_cache(None)
def radius_box(lo,hi):
    return A((lo+hi)/2,(hi-lo)/2)

def children(box):
    i=max(range(len(box)),key=lambda i:box[i][1]-box[i][0])
    x,y=box[i]
    m=(x+y)/2
    for lr in ((x,m),(m,y)):
        yield box[:i]+(lr,)+box[i+1:]

def prove(box,predicate,depth=0,limit=42):
    if predicate(*box):
        return 1,depth
    assert depth<limit,(predicate.__name__,box)
    (n,h),(m,k)=[prove(t,predicate,depth+1,limit) for t in children(box)]
    return n+m,max(h,k)

def h(i,j):
    if i==j:return O
    return 2-Q((i^j).bit_count(),4)

def triples():
    """Representatives fixing the first label at zero."""
    return {(h(0,q),h(0,r),h(q,r)):(q,r) for q in range(1,128) for r in range(1,128)
            if q!=r and max(h(0,q),h(0,r),h(q,r))<=1}

if __name__=="__main__":
    assert __debug__
    for v in triples():print(v)
