"""Combination of intra-cluster and mixed angular estimates."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"large"))
from check import *
from multiplicity import cyclic
K=Q(5,4)
U=Q(633,1000)**2
W=Q(715,1000)**2
X0=Q(51,50)
def penetration(x,h):
    return inc(x,h).max(Q(53,50)-mingap(*x,O,T,h))
def spending(x,y,c):
    h=max(c[0],M-min(O,x[1])-min(O,y[1]))
    if h>c[1]:return True
    gamma=mingap(*x,*y,h)
    if gamma>phi(x[0])+phi(y[0]):return True
    free=gamma-penetration(x,L-c[1])-penetration(y,L-c[1])-Q(1,10)
    if not free>0:return False
    first=Q(5,18)
    step=(d-first)/64
    cost=A(0)
    for k in range(1,65):
        t=first+k*step
        cost+=A(0).max(phi(x[0],t)+phi(y[0],t)-gamma)
    return step*cost < B*free
if __name__=="__main__":
    print("Combined cost",prove(((H,C),(H,C),(H,O)),spending,limit=35))

def critical_adjacent(a,b):
    c=A(L-min(a[1],b[1])).max(A(M-a[1]-b[1])-shift_bound(X0)/2)
    if c>1:return True
    ang=gap(U,W,O)+gap(W,d,a[0])+gap(U,d,b[0])+acos(1-c/(2*d))
    return ang>2*pi

def critical_apex(n):
    assert shift_bound(X0)/2<Q(1,25)
    for i,j in product(range(n),repeat=2):
        a,b=H+Q(i,2*n),O-Q(i+1,2*n)
        l,m=H+Q(j,2*n),max(H,O-Q(j+1,2*n)-Q(1,25))
        cyclic([U,W,W,H,H],[[0,K,K,a,b],[K,0,O,l,m],[K,O,0,l,m],
                            [a,l,l,0,H],[b,m,m,H,0]])

if __name__=="__main__":
    assert W<V and U<H-Q(9,10)*(X0-O)
    print("Critical support",prove(((H,O),(H,O)),critical_adjacent))
    critical_apex(8)
    print("Critical apex in 64 boxes")
    assert pi/4+2*J(K)<pi/2
    assert gap(T,C,C)>pi/4+J(K)
    assert gap(T,2,K)>pi/4
    assert gap(C,C,K)>J(T)+J(K)
    assert gap(C,2,K)>J(T)
    assert mingap(H,C,O,T,H)>Q(11,20)
    assert 2*phi(K,H)<2*Q(399,1000)+Q(59,100)
    assert phi(O,H)+phi(K,H)<Q(11,20)+Q(399,1000)+Q(59,100)
    print("Mixed comparisons verified")
