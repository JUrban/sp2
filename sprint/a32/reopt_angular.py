"""Independent D5 signed angular test on a44 and a45 witnesses.

Run reopt.py for the count, radial and density comparisons.
Here all decisions are exact. Decimal gains are printed only for readability.
"""
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb
from pathlib import Path
import numpy as np
from flint import fmpq as Q, fmpq_mpoly_ctx as ctx, fmpz_mat as IM
from local_counts import (X, L, T, Matrix, Polynomial, matrix, positive,
                          coordinates, harmonics, M, read, d5, li, rows)

here = Path(__file__).resolve().parents[1] / 'a45/reopt'
assert sha256(li.read_bytes()).hexdigest() == 'c1f95d7f3f507f2fe4ab7b57f01432007da5d012d9d41c797230fc80df35b1f2'
data = read(li)
B = [[matrix(b) for b in layer] for layer in data['Bs']]
G = harmonics(5, 16)
N = 15
scale = 2**27
t = lambda i: Q(i, 1000)


def price(domain):
    assert domain in [505, 510]
    c = [Q(row[0],10**7) for row in rows]
    h = [Q(sum(row),10**7) for row in rows]
    b1, b2 = 29*c[1]-h[1], 13*c[2]-h[2]
    coeff = [2*(b1*b2-42*c[2]), 18*b2, 144]
    W = Polynomial()
    for j,row in enumerate(rows):
        f = sum(v*p for v,p in zip(row,harmonics(5-j,len(row)-1)))/10**7
        y = f((2*(j+1)*X-j)/(j+2))
        W += Q(2383, 24000)*coeff[j]*(y-y(t(120)))
    points = [-1000,-910,-870,120,220,245,255,280,380,490,495,497,500,domain]
    polys = [20,10,0,-W,9000*(X-t(220))**2-W,0,5,35,110,110-17000*(X-t(490)),
             25,8000*(t(500)-X),6000*(X-t(500))]
    return [(t(a),t(b),q) for a,b,q in zip(points,points[1:],polys)]


def kernel(blocks, basis):
    x,y,z = ctx.get(('x','y','z')).gens()
    def embed(f, var):
        return sum(v*var**i for i,v in enumerate(f.coeffs()))
    b = [embed(f,x) for f in basis]
    d = [embed(f,y) for f in basis]
    u = 2*(z-x*y)
    v = (1-x*x)*(1-y*y)
    J = [x**0, u]
    # Homogeneous U_l, divided by l+1 for normalization in dimension four.
    while len(J) < len(blocks):
        J.append(u*J[-1]-v*J[-2])
    raw = 0
    for l,A in enumerate(blocks):
        assert A == A.transpose() and A.nrows() == len(blocks)-l
        R = sum(A[i,j]*b[i]*d[j] for i,j in product(range(A.nrows()), repeat=2))
        raw += Q(1,l+1)*R*J[l]
    w = Q(1,3)*(raw + raw.compose(y,z,x) + raw.compose(z,x,y))
    assert w == w.compose(z,y,x) and w == w.compose(y,z,x) and max(w.degrees()) < N
    return w


@cache
def li_kernel():
    return M*sum(kernel(layer,L) for layer in B)


def witness(path, n, borrow):
    o = read(path)
    assert (o['n'],o['borrow']) == (n,borrow)
    den = o['scale']
    assert den > 0 and len(o['g']) == 16 and len(o['F']) == N
    g = [Q(v,den) for v in o['g']]
    assert min(g) >= 0
    f = [matrix(a,den) for a in o['F']]
    for j,A in enumerate(f):
        for layer in B[:borrow]:
            if j < len(layer):
                b = layer[j]
                R = Matrix([coordinates(p,T[:N-j]) for p in L[:b.nrows()]])
                A = A + M*R.transpose()*b*R
        positive(A)
    W = kernel(f,T)
    r = Q(o['r'],den)
    repeated = sum(v*X**(i+j) for ((_,i,j),v) in W.terms())
    assert repeated(1) == W(1,1,1) == sum(f[0].entries())
    P = repeated+r+sum(v*p for v,p in zip(g,G[1:]))
    benefit = comb(n,2)*r-n*(repeated(1)/6+sum(g)/2)
    return W, P, benefit


def bern(f, a, b):
    # Homogenize f((a+b*t)/(1+t)) to degree 14.
    assert f.degree() < N
    g = sum((v*(a+b*X)**j*(1+X)**(N-1-j) for j,v in enumerate(f.coeffs())), Polynomial())
    return [g[j]/comb(N-1,j) for j in range(N)]


def partition(P,n,domain):
    cheb = list(T)
    for j in range(N,29):
        cheb.append(2*X*cheb[-1]-cheb[-2])
    def split(a,b,f):
        g = f((a+b)/2+(b-a)*X/2)
        c = coordinates(g,cheb)
        err = sum(map(abs,c[N:]))
        if err > Q(1,10**7):
            assert b-a > Q(1,10**5)
            yield from split(a,(a+b)/2,f)
            yield from split((a+b)/2,b,f)
            return
        majorant = err+sum(v*q for v,q in zip(c,T))
        vals = [int((v*scale).ceil()) for v in bern(majorant,Q(-1),Q(1))]
        assert max(map(abs,vals)) < 2**58
        yield ((a,b), np.array(vals,dtype=np.int64))
    for a,b,q in price(domain):
        yield from split(a,b,(P-q)/(n-2))


@cache
def transform(a,b):
    return Matrix([bern(X**i,a,b) for i in range(N)]).transpose().numer_denom()


def powers(w):
    # Rows x, columns (y,z). The project operation cycles the axes.
    A = Matrix(N,N*N)
    for (i,j,k),v in w.terms():
        A[i,N*j+k] = v
    return A.numer_denom()


def project(data,interval):
    mat,den = data
    U,d = transform(*interval)
    out = (U*mat).transpose()
    return IM(N,N*N,out.entries()),d*den


def ceiling(data):
    mat,d = data
    vals = [int(-((-x*scale)//d)) for x in mat.entries()]
    assert max(map(abs,vals)) < 2**58
    return np.array(vals,dtype=np.int64).reshape((N,N,N))


def impossible(box):
    (l,L),(m,H),(r,R) = box
    if max(l,m)>R or l>H:
        return True
    # Max of 1-x^2-y^2-z^2+2xyz is at a vertex, an edge stationary
    # point x=yz (up to permutation), a face stationary point or the origin.
    # Inside a face the two free variables vanish, unless the fixed one
    # is +/-1, when the stationary line extends to an edge.
    if sum(int(a<=0<=b) for a,b in box) >= 2:
        return False
    for i, (a,b) in enumerate(box):
        for y,z in product(box[i-1],box[i-2]):
            if a <= y*z <= b:
                return False
    return all((x-y*z)**2 > (1-y*y)*(1-z*z) for x,y,z in product(*box))


left = np.array([[comb(i,j)*2**(N-1-i) for j in range(N)] for i in range(N)],dtype=np.int64)
right = left[::-1,::-1].copy()


def children(A,axis):
    V = np.moveaxis(A,axis,0).reshape(N,-1)
    if max(-int(V.min()),int(V.max())) < 2**48:
        for B in (left,right):
            u = -((B@(-V))>>(N-1))
            yield np.moveaxis(u.reshape((N,)*3),0,axis)
    else:
        L,R = np.empty_like(V),np.empty_like(V)
        for i in range(N):
            L[i] = V[0]
            R[-1-i] = V[-1]
            V = (V[1:]+V[:-1]+1)>>1
        for u in (L,R):
            yield np.moveaxis(u.reshape((N,)*3),0,axis)


def verify(path,n,borrow,eps,domain=505):
    print(path.name,sha256(path.read_bytes()).hexdigest(),flush=True)
    W, P, benefit = witness(path,n,borrow)
    gain = benefit-comb(n,3)*eps
    pieces = list(partition(P,n,domain))
    print('gain',float(gain),'epsilon',eps,'intervals',len(pieces),flush=True)
    visited = [0,0,0]

    def visit(box,u,v,depth):
        regular = box[0][0] >= t(490)
        zero = box[0][1] <= t(224) or sum(b for _,b in box) <= t(1160)
        if zero:
            assert v is not None
            u = None
        if box[0][0] > t(224) and sum(a for a,_ in box) > t(1160):
            v = None
        if u is not None and int(u.max()) <= scale*(eps+t(150)*regular):
            visited[0]+=1
            return
        if zero and int(v.max()) <= scale*eps:
            visited[1]+=1
            return
        if impossible(box):
            visited[2]+=1
            return
        assert depth < 100, box
        axis = max(range(3),key=lambda j:box[j][1]-box[j][0])
        a,b = box[axis]
        def split(A):
            return children(A,axis) if A is not None else (None,None)
        for child,w,h in zip(((a,(a+b)/2),((a+b)/2,b)),split(u),split(v)):
            visit(box[:axis]+(child,)+box[axis+1:],w,h,depth+1)

    def recur(index,box,fees,A,H):
        if len(box) == 3:
            if impossible(box):
                visited[2] += 1
                return
            price = fees[0][:,None,None]+fees[1][None,:,None]+fees[2][None,None,:]
            u = None if box[0][1] <= t(224) or sum(b for a,b in box)<=t(1160) else ceiling(A)+price
            v = None if box[0][0] > t(224) and sum(a for a,b in box)>t(1160) else ceiling(H)+price
            visit(box,u,v,0)
            return
        for i in range(index,len(pieces)):
            interval, fee = pieces[i]
            recur(i,box+(interval,),fees+(fee,),project(A,interval),project(H,interval))
    recur(0,(),(),powers(W),powers(W+li_kernel()))
    print('leaves direct zero excluded',*visited,flush=True)
    return gain


# Every tolerance used by the count checker is at least the tolerance
# verified here for the corresponding witness, count and shell choice.
TRIALS = {
    d5/'first44.json': (44,1,t(13),505),
    d5/'first45.json': (45,1,t(10),505),
    d5/'wide45.json': (45,2,t(7),510),
    here/'both4.json': (45,2,Q(32,10000),505),
    d5/'free46.json': (46,0,t(200),505),
    here/'newwide.json': (45,2,Q(65,10000),510),
    here/'newfirst2.json': (45,1,Q(17,10000),505),
    here/'both7.json': (45,2,Q(45,10000),505),
    d5/'free43.json': (43,0,Q(54,10000),505),
    d5/'free44.json': (44,0,Q(35,10000),505),
    here/'new44.json': (44,1,Q(1775,100000),505),
    here/'newfirst3.json': (45,1,Q(24,10000),505),
    here/'newwide2.json': (45,2,Q(47,10000),510),
    here/'both8.json': (45,2,Q(184,100000),505),
}


def example():
    # The unmodified first44 witness needs a larger uniform tolerance
    # than .007. This is separate from all published comparisons.
    W,P,_ = witness(d5/'first44.json',44,1)
    a,b = t(-769),Q(29,80)
    assert 1-2*a*a-b*b+2*a*a*b>0
    v = W(a,a,b) + li_kernel()(a,a,b) + (2*P(a)+P(b)-35)/42
    assert v>Q(973,100000)
    print('first44 residual at',a,a,b,float(v),flush=True)


if __name__ == '__main__':
    example()
    for path,args in TRIALS.items():
        verify(path,*args)
