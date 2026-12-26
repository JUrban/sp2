"""Directed angular checks for the protected directions of the binary allocation."""
from common import *

d=D**2
u=Q(633,1000)**2
v=Q(715,1000)**2
w=Q(3,4)**2
def circum(x,y,c):
    return x*y*c/(4*x*y-(x+y-c)**2)

def critical(a,b,c):
    # Side a is the one to the companion being bounded.
    x,y,r=(radius_box(*box) for box in (a,b,c))
    z=(x+y-r)/(2*(x*y).sqrt())
    t=(y/(4*d)).sqrt()
    projection=x.sqrt()*(z*t+((1-z*z)*(1-t*t)).sqrt())
    return projection>root(u) and x+d-2*D*projection<v

def first_order(box):
    # Radius squares p,s on the integral edge. s upper from d_p lower.
    x,X=box
    s=A(T)*(1-root(2*x))+x
    if not s>=X:return False
    for a,b,j in triples():
        g=acos((s+d-a)/(2*(s*d).sqrt()))
        if not pi/2+g+gap(X,d,b)+gap(d,d,j)>2*pi:
            return False
    return True

def split_order(p,s):
    if s[1]<p[0]:return True
    # q between p and s on a smaller arc.
    return gap(p[1],d,H)+gap(s[1],d,H)>gap(p[0],s[0],T)

def cyclic(radii,squares,companions=()):
    n=len(radii)
    costs={}
    for i in range(n):
        for j in range(i):
            c=gap(radii[i],radii[j],squares[i][j])
            if (j,i) in companions:
                c=c.max(pi/2)
            costs[i,j]=costs[j,i]=c
    for order in permutations(range(1,n)):
        b=(0,)+order+(0,)
        if b[1]>b[-2]:continue
        assert sum(costs[i,j] for i,j in zip(b,b[1:]))>2*pi,(b,radii,squares)
def multiple():
    for k in (2,3):
        radii=(H,w)*k+(d,)*(3-k)
        for a,b,j in triples():
            matrix=((1,a,b),(a,1,j),(b,j,1))
            square=[[matrix[i//2][l//2] for l in range(len(radii))] for i in range(len(radii))]
            cyclic(radii,square,[(2*i,2*i+1) for i in range(k)])
    print('Two and three integral companions verified')

def apex():
    count=0
    for (a,b,j),(q,r) in triples().items():
        for l,m in {(h(q,s),h(r,s)) for s in range(128) if h(0,s)==T}:
            square=[[0,T,T,a,b],[T,0,O,l,m],[T,O,0,l,m],[a,l,l,0,j],[b,m,m,j,0]]
            radii=[u,v,v,H,H]
            if min(l,m)<H:
                # The opposite site is omitted, the fifth gap constraints suffice.
                i=3 if l<m else 4
                del radii[i];del square[i]
                for row in square:del row[i]
            assert min(square[i][k] for i in range(len(radii)) for k in range(i))>=H
            cyclic(radii,square)
            count+=1
    print('Critical apex signatures',count)
if __name__=='__main__':
    assert __debug__ and circum(P,G,G)<u
    print('Short critical companion',prove(((O,P),(T,G),(T,G)),critical))
    print('Apex critical companion',prove(((T,G),(T,G),(O,P)),critical))
    assert T*(1-root(2*u))+u>v and T*(1-root(2*d))+d<w
    print('One integral companion adjacent',prove(((d,H),),first_order))
    print('One integral companion separated',prove(((d,H),(d,w)),split_order))
    multiple()
    apex()
