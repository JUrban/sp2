"""The unoccupied part of the three-neighbor tests."""
from common import *
from itertools import product,combinations_with_replacement
import numpy as np
from volume import volume,half,ratio
E0=[Q(x,100) for x in (-100,-60,-40,-10,-4,0,5,50)]
def spot(i):
    # 0 below -.6, 1 [-.6,-.4], 2 [-.4,-.1],
    # 3 [-.1,-.04], 4 [-.04,0], 5 [0,.05], 6-7 above .05
    H0=(X+Q(1,25))*(Q(1,20)-X) if i in (4,5) else Poly()
    H1=100*(X+Q(3,5))*(-Q(2,5)-X) if i==1 else Poly()
    H2=-400*X*(X+Q(1,10)) if i in (3,4) else Poly()
    return [L[0],X,L[2],500*H0,(20*X-Q(1,10))*500*H0,H1,H2]
def price(i,s):
    return sum(prices[s:])*(X-Q(1,2))*(i==7)+(bump*spot(i)[3]/500 if s==0 else Poly())

def tensor(blocks,basis1,basis2,d):
    mats=[Mat(d+1,d+1) for i in range(d+1)]
    for B in blocks:
        for ell,m in enumerate(B):
            P=ultras(6,ell)[ell]
            for j in range(ell//2+1):
                k=ell-2*j
                for a in range(k+1):
                    f=(1-X**2)**j*X**a
                    def V(basis):
                        v=[f*p for p in basis[:m.nrows()]]
                        assert all(p.degree()<=d for p in v)
                        return Mat([[p[i] for i in range(d+1)] for p in v])
                    mats[k-a]+=V(basis1).transpose()*m*V(basis2)*(P[k]*comb(k,a)*(-1)**a)
    return np.array([[[mats[k][i,j] for k in range(d+1)]
                      for j in range(d+1)] for i in range(d+1)],dtype=object)
@lru_cache(maxsize=3)
def base(s):
    d=[10,10,6][s]
    return tensor(Bs[s:],L,L,d)
@lru_cache(maxsize=64)
def loc(i,j):
    m0=Mat([[Ms[0][u,v] for v in range(7)] for u in range(7)])
    return tensor([[m0,*Ms[1:]]],spot(i),spot(j),10)
def mixed(s,i,j):
    A=base(s)
    if s==0:A=A+loc(i,j)
    A=A.copy()
    p=price(i,s)
    for k in range(p.degree()+1):A[k,0,0]-=3*p[k]
    return A
def poly(s,t):
    i,j,k=t
    return (mixed(s,i,j)+mixed(s,j,k).transpose(2,0,1)+mixed(s,k,i).transpose(1,2,0))*Q(10**6,3)
def roots(s):
    b=breaks[s+1]
    ends=E0+[1-2/b**2]
    intervals=dict(enumerate(zip(ends,ends[1:]))) if s==0 else {6:(Q(-1),Q(1,2)),7:tuple(ends[7:])}
    for t in combinations_with_replacement(intervals,3):
        yield t,tuple(intervals[i] for i in t)
def bern_exact(T,box):
    N=len(T)
    for a,b in box:
        V=bernmatrix(a,b,N-1)*Mat(T.reshape(N,N*N).tolist())
        T=np.array(V.entries(),object).reshape(N,N,N).transpose(1,2,0)
    return T
def ceil(T,S):
    y=[int((x*S).ceil()) for x in T.ravel()]
    assert max(map(abs,y))<2**60
    return np.array(y,dtype=np.int64).reshape(T.shape)
@lru_cache(maxsize=3)
def splitmat(n):
    l=np.array([[comb(i,j)<<(n-i) for j in range(n+1)] for i in range(n+1)],dtype=np.int64)
    return np.vstack([l,l[::-1,::-1]])
def split(X,d):
    B=X.swapaxes(0,d)
    n=len(B)-1
    S=splitmat(n)
    M=((S@B.reshape(n+1,-1))+((1<<n)-1))>>n
    return (V.swapaxes(0,d) for V in M.reshape((2,)+B.shape))
def gram(box,n,S):
    v=[]
    for lo,hi in box:
        V=bernpolys([X,X**2],lo,hi,n)
        v.append([(V[i,0],V[i,1]) for i in range(n+1)])
    return ceil(np.array([1+2*x*y*z-x2-y2-z2 for (x,x2),(y,y2),(z,z2) in product(*v)],object).reshape((n+1,)*3),S)
def dual(U,G,target,cap=10**9):
    # U-target <=0 whenever G>=0 under coefficient upper bounds
    V=U-target
    m=V>0
    if np.max(G[m])>=0:return False
    K=10000
    t=int(np.max((V[m]*K-1)//(-G[m])))+1
    if t>cap:return False
    return np.max(K*V+t*G)<=0
def determinant(x,y,z):
    return 1+2*x*y*z-x*x-y*y-z*z

def check(s,eps,maxdepth=66,modifier=None,degree=None,extended=False):
    S=10**7
    target=int((-eps*S).floor())
    assert -10**6<=target<0
    count=0
    tight=modifier is not None
    if tight and s==0:
        import regular
        regular.majorant()
    def rec(U,G,b,k):
        nonlocal count
        count+=1
        if b[0][0]>b[1][1] or b[1][0]>b[2][1]:return
        if G.max()<0:return
        z=int(U.max())
        m=ratio-sum(max(Q(0),a-half,half-c) for a,c in b)/2
        if m<=0 or (tight and (s==0 or extended) and t==(6,6,6)):
            if z<=target or (G.min()<0 and dual(U,G,target,10**7 if tight else 10**9)):return
        elif tight and s==0 and set(t)<={6,7} and regular.inside(b):return
        elif z<=target:
            det=min(determinant(*x) for x in product(*b))
            if det>0:
                rhs=Q(target-z,S)**2*det
                if rhs>=(Q(987,12000)*10**6*m**5)**2:return
                if rhs>=volume(s,b)**2:return
        if k==0 or U.min()>target:
            lo,hi=zip(*b)
            if k==0 or any(determinant(*x)>=0 for x in product(*b)):
                raise RuntimeError(s,[float(x) for x in lo],[float(x) for x in hi],float(U.min())/S,float(U.max())/S,k,count)
        axis=max(range(3),key=lambda j:b[j][1]-b[j][0])
        a,c=b[axis]
        m=(a+c)/2
        for ab,H,J in zip([(a,m),(m,c)],split(U,axis),split(G,axis)):
            rec(H,J,b[:axis]+(ab,)+b[axis+1:],k-1)
    for t,b in roots(s):
        d=[10,10,6][s] if degree is None else degree
        assert 1<=d<=13
        g=gram(b,d,10**10 if tight else S)
        assert abs(g).max()<=(10**11 if tight else 10**8)
        if g.max()<0:continue
        A=poly(s,t)
        if modifier is not None:A=modifier(s,t,A)
        if tight and (s==0 or extended) and t==(6,6,6):
            import pointwise
            pointwise.test(A,eps,s)
        elif tight and s==0 and set(t)<={6,7}:regular.compare(t,A,eps)
        assert A.shape==(d+1,)*3
        U=ceil(bern_exact(A,b),S)
        assert abs(U).max()<2**48,(s,t,abs(U).max())
        rec(U,g,b,maxdepth)
    print('triple',s,eps,count,flush=True)
if __name__=='__main__':
    for s in range(3):check(s,Q(1,1000))
