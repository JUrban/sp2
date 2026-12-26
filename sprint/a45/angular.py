
"""Additional near-neighbor angular inequality in dimension six."""
from common import *
import numpy as np
from pairs import split

def chebyshev(d):
    p=[Poly([1]),X]
    for k in range(1,d):p.append(2*X*p[-1]-p[-2])
    return p[:d+1]

def tensor(blocks,basis):
    # Return exact coefficient array of symmetrized BV polynomial.
    d=max(len(B) for B in blocks)-1
    mats=[Mat(d+1,d+1) for i in range(d+1)]
    for B in blocks:
        g=len(B)-1
        for ell,m in enumerate(B):
            assert m.nrows()==g+1-ell and m==m.transpose()
            P=ultras(5,ell)[ell]
            for j in range(ell//2+1):
                k=ell-2*j
                for a in range(k+1):
                    f=(1-X**2)**j*X**a
                    v=[f*p for p in basis[:g+1-ell]]
                    assert all(p.degree()<=d for p in v)
                    V=Mat([[p[i] for i in range(d+1)] for p in v])
                    mats[k-a]+=V.transpose()*m*V*(P[k]*comb(k,a)*(-1)**a)
    return np.array([[[ (mats[k][i,j]+mats[i][j,k]+mats[j][k,i])/3
                         for k in range(d+1)] for j in range(d+1)] for i in range(d+1)],dtype=object)
@lru_cache(maxsize=1)
def li():
    return tensor(Bs,L)*10**6
def add(X,Y):
    v=Y.copy()
    d=len(X)
    assert d<=len(Y)
    v[:d,:d,:d]+=X
    return v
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
def psd(m):
    assert m==m.transpose()
    for i in range(1,m.nrows()+1):
        assert Mat([[m[r,c] for r in range(i)] for c in range(i)]).det()>0
def read(path):
    w=json.loads(Path(path).read_text())
    scale=w['scale']
    mats=[Mat([[Q(v,scale) for v in row] for row in m]) for m in w['F']]
    gs=[Q(v,scale) for v in w['g']]
    assert len(gs)<=14 and min(gs)>=0 and len(mats)<=13
    for m in mats:psd(m)
    P=chebyshev(len(mats)-1)
    H=(2*bil([1]*len(P),mats[0],P)+sum(bil(P[:len(P)-i],B,P[:len(P)-i])*(1-X**2)**i for i,B in enumerate(mats)))/3
    c=sum(mats[0].entries())/6+sum(gs)/2
    r=Q(w['r'],scale)
    a=H+sum(x*q for x,q in zip(gs,G[1:]))+r
    return w,tensor([mats],P),a,c,r

def angleprices():
    return [(Q(a,100),Q(b,100),v) for a,b,v in [
        (-100,-91,50),(-91,-87,4),(-87,22,0),(22,25,5),(25,30,18),(30,49,45),(49,50,0),(50,51,0)]]
def pairbound(poly,w,eps=Q(2,10000)):
    for a,b,v in angleprices():
        if a==Q(49,100):v=4000*(Q(1,2)-X)
        if a==Q(1,2):v=1000*(X-Q(1,2))
        f=eps-poly+(1-w)*v
        def rec(x,y,k):
            if min(bernpolys([f],x,y,f.degree()).entries())>=0:return
            assert k>0,(x,y,float(f(x)))
            z=(x+y)/2
            rec(x,z,k-1)
            rec(z,y,k-1)
        rec(a,b,24)

def roots():
    for k in range(4):
        yield tuple([(Q(-1),Q(1,2))]*(3-k)+[(Q(1,2),Q(51,100))]*k)
def low(a,b):
    if a>=Q(1,2):return 1000*(a-Q(1,2))
    if a>=Q(3,10):return min(45,4000*(Q(1,2)-b))
    if a>=Q(1,4):return min(18,4000*(Q(1,2)-b))
    if a>=Q(22,100):return min(5,4000*(Q(1,2)-b))
    if b<=Q(-91,100):return 50
    if b<=Q(-87,100):return 4
    return 0
def triplebound(T,w,eps=Q(4,10000),bonus=Q(0)):
    V=add(T,li())
    S=10**7
    seen=0
    def rec(box,P,H,k):
        nonlocal seen
        seen+=1
        if box[0][0]>box[1][1] or box[1][0]>box[2][1]:return
        target=eps+w*sum(low(x,y) for x,y in box)
        if box[0][0]>=Q(49,100):target+=bonus
        z=int((target*S).floor())
        if int(P.max())<=z:return
        if sum(b for a,b in box)<-Q(3,2):return
        if 1+2*max(x*y*z for x in box[0] for y in box[1] for z in box[2])<sum(max(a,-b,0)**2 for a,b in box):return
        if sum(b for a,b in box)<=Q(119,100) and int(H.max())<=z:return
        assert k>0,(box,float(target),P.max()/S,H.max()/S)
        d=max(range(3),key=lambda j:box[j][1]-box[j][0])
        a,b=box[d]
        m=(a+b)/2
        for sub,U,Z in zip([(a,m),(m,b)],split(P,d),split(H,d)):
            rec(box[:d]+(sub,)+box[d+1:],U,Z,k-1)
    for box in roots():
        rec(box,ceil(bern_exact(T,box),S),ceil(bern_exact(V,box),S),60)
    print('angular boxes',seen)
def check(path):
    params,T,poly,c,r=read(path)
    n=params['n']
    w=Q(params['w'])
    assert w==Q(3,5) and len(params["F"])==7 and len(params["g"])==14
    pairbound(poly,w)
    eps=Q(4,10000)
    assert n==79
    for i,floor in [(75,1727),(76,1829),(77,1933),(78,2038),(79,2157)]:
        assert comb(i,2)*(r-Q(2,10000))-c*i-comb(i,3)*eps>floor
    print('gain',float(comb(n,2)*(r-Q(2,10000))-c*n-comb(n,3)*eps))
    triplebound(T,w/(n-2),eps,Q(31,100))
if __name__=='__main__':
    import sys
    check(sys.argv[1])

