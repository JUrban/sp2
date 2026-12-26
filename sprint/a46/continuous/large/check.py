"""Directed angular checks for the cluster case."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"hybrid"/"binary"))
from common import *
D=Q(3,5)
T=Q(113,100)
EX=Q(69,50)
d=D**2
B=A(d)-1/pi
C=4*d
V=Q(9,16)
L=Q(3,2)
M=Q(5,2)
Amax=Q(97,100)
assert H<d+T*(1-root(2*d))<V

@lru_cache(None)
def shift_bound(X):
    assert X<=T
    return 1-root(1-7*(X-1))

@lru_cache(None)
def vmax(x,X):
    return A(x)+X*(1-root(2*x))

def adjacent(x,X,a,b):
    if x[0]>H-Q(9,10)*(X[0]-1):return True
    v=vmax(x[0],X[1])
    c=A(L-min(a[1],b[1])).max(A(M-a[1]-b[1])-shift_bound(X[1])/2)
    if c>1:return True
    ang=acos((x[1]+v-X[0])/(2*(v*x[1]).sqrt())).max(pi/2)
    other=acos((v+d-a[0])/(2*(v*d).sqrt()))+gap(x[1],d,b[0])+acos(1-c/(2*d))
    return ang+other>2*pi

def split(x,s):
    if s[1]<x[0]:return True
    return gap(x[1],d,H)+gap(s[1],d,H)>gap(x[0],s[0],T)

def compatible(i,j,k):
    return len({i//2,j//2,k//2})==3

def multiple(k,n):
    radii=(H,V)*k+(d,)*(3-k)
    m=len(radii)
    for order in permutations(range(1,m)):
        if order[0]>order[-1]:continue
        row=(0,)+order
        for i in range(m):
            if not compatible(row[i-1],row[i],row[(i+1)%m]):
                row=row[i:]+row[:i]
                break
        row=row+(row[0],)
        vals=[A(0) for _ in range(n)]
        for idx,(i,j) in enumerate(zip(row,row[1:])):
            suf=[vals[-1]]
            for a in vals[-2::-1]:
                suf.append(suf[-1].min(a))
            vals=[(suf[min(l+1,n-1)] if idx and compatible(row[idx-1],i,j) else suf[-1])+
                  (pi/2 if i//2==j//2 else gap(radii[i],radii[j],H+Q(l,2*n)))
                  for l in range(n)]
        assert all(t>2*pi for t in vals),(k,n,row,min(float(t) for t in vals))

@lru_cache(None)
def phi(x,t=d):
    return A(0) if x>=4*t else root(x/(4*t)).acos()

def empty(x,y,t,l):
    if x[1]+y[1]<L:return True
    return mingap(*x,*t,l[0])+mingap(*y,*t,L-l[1])>phi(x[0])+phi(y[0])

def inc(x,h):
    return A(0).max(Amax-mingap(*x,O,EX,h))

def budget(x,y,c):
    h=max(c[0],M-min(O,x[1])-min(O,y[1]))
    if h>c[1]:return True
    gamma=mingap(*x,*y,h)
    if gamma>phi(x[0])+phi(y[0]):return True
    free=gamma-inc(x,L-c[1])-inc(y,L-c[1])-Q(1,10)
    if not free>0:return False
    first=Q(5,18)
    step=(d-first)/64
    cost=A(0)
    for k in range(1,65):
        t=first+k*step
        cost+=A(0).max(phi(x[0],t)+phi(y[0],t)-gamma)
    return step*cost < B*free

if __name__=="__main__":
    assert __debug__
    for k in (2,3):
        multiple(k,128)
        print("Multiple support cycle case",k)
    print("Split",prove(((d,H),(d,V)),split))
    print("Adjacent",prove(((d,H),(O,T),(H,O),(H,O)),adjacent,limit=50))
    print("Empty",prove(((H,C),(H,C),(H,EX),(H,O)),empty))
    print("Budget",prove(((H,C),(H,C),(H,O)),budget,limit=45))


def far(x,y,t,l):
    if x[1]+y[1]<L:return True
    b=max(l[0],L-x[1])
    c=max(L-l[1],L-y[1])
    return mingap(*x,*t,b)+mingap(*y,*t,c)>phi(x[0])+phi(y[0])

def charge(x,r):
    return (d*phi(x,r)-root(x*(4*r-x))/4)/B

def J(x):
    return charge(x,d)

def cap_rate(x):
    X=radius_box(*x)
    r=H-Q(9,10)*(X-O)
    return 2*d+2*r-X-Q(9,5)*X*(r-d)/r>4*B

if __name__=="__main__":
    print("Other endpoints",prove(((H,C),(H,C),(EX,C),(H,O)),far))
    assert 2*mingap(H,C,EX,C,H)+gap(C,C,O)>2*phi(H)
    assert mingap(H,C,EX,C,H)>Q(1,20)
    assert J(EX)<Q(1,20)
    r=Q(4,9)
    assert (2*d+2*r-T)/(4*B)>Q(14,5)
    assert (H-d)/(4*B)<Q(17,20)
    print("Cap derivative",prove(((O,T),),cap_rate))
    assert J(T)<Q(618,1000)<pi/4-(T-1)
    assert J(EX)<pi/4-(EX-1)
    assert pi/4-(T-1)<Q(67,100)
    assert phi(C,H)>Q(55,100)>J(Q(6,5))
    assert phi(Q(6,5),H)>J(T)
    assert charge(O,r)<Q(953,1000)
    assert charge(Q(101,100),r)<Q(92,100)
    assert gap(C,C,O)>Q(84,100)
    assert J(Q(32,25))<Q(221,1000)
    assert J(Q(143,100))<Q(1,100)
    assert gap(C,2,O)>Q(618,1000)
    assert gap(T,2,C)>Amax
    assert gap(T,C,C)>Q(11,10)
    assert gap(Q(101,100),2,EX)>Q(953,1000)
    assert gap(T,2,EX)>Q(92,100)
    assert gap(O,C,EX)<Q(23,20)
    assert A(Q(4,7)).acos()<Amax
    assert 2*(Q(953,1000)+J(Q(6,5)))<pi-2*(Q(23,20)-Amax)
    print("Reservation inequalities verified")
