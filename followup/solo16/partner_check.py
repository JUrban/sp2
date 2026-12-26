"""Exact certificate check for partner.md. Requires python-flint and NumPy."""
import json,sys,math
from pathlib import Path
from math import comb,factorial as fac
from functools import lru_cache
import numpy as np
from flint import fmpq as Q,fmpq_poly as Poly,fmpq_mpoly_ctx as ctx,fmpq_mat
N=65535
X=Poly([0,1])
A=ctx.get(("x","y","u"))
x,y,u=A.gens()

def require(cond,*detail):
    if not cond: raise ValueError(*detail)

def ray(q,depth=0):
    c=q.numer().coeffs()
    if min(c)>=0:return 1
    require(depth<92 and c[0]>0 and c[-1]>0,'ray',depth,c[:1],c[-1:])
    hi=q(X+1)
    lo=Poly(Poly(q.coeffs()[::-1])(X+1).coeffs()[::-1])
    return ray(lo,depth+1)+ray(hi,depth+1)

def interval(q,l,r):
    c=q(l+(r-l)*X).coeffs()
    require(len(c)==q.degree()+1)
    return ray(Poly(c[::-1])(X+1))

@lru_cache(None)
def transform(n):
    return np.array([[comb(i,j)*fac(j)*fac(n-j) for j in range(n+1)] for i in range(n+1)],dtype=object)

def bernstein(p):
    # For each variable transform to the Bernstein basis up to a global positive scalar.
    deg=list(map(int,p.degrees()))
    a=np.zeros([1+n for n in deg],dtype=object)
    terms=p.to_dict()
    den=math.lcm(*(int(v.q) for v in terms.values()))
    for index,q in terms.items():a[index]=int(q.p)*(den//int(q.q))
    for j,d in enumerate(deg):
        b=a.swapaxes(0,j)
        a=(transform(d)@b.reshape((d+1,-1))).reshape(b.shape).swapaxes(0,j)
    # Round down after a common positive rescaling, with room for addition and differences.
    h=max(abs(i) for i in a.flat)
    require(h>0)
    return np.asarray(((1<<59)*a)//h,dtype=np.int64)

def split(a):
    n=len(a)
    b=a.copy()
    lo=np.empty_like(a)
    hi=np.empty_like(a)
    for j in range(n):
        lo[j]=b[0]
        hi[n-j-1]=b[-1]
        b=(b[:-1]+b[1:])//2
    return lo,hi

def cells(a,path=()):
    if a.min()>=0:return 1
    corners=a[np.ix_(*[[0,n-1] for n in a.shape])]
    require(len(path)<92 and corners.min()>=0,'unresolved box',path,corners.tolist())
    j=max(range(a.ndim),key=lambda j:np.abs(np.diff(a,axis=j)).max(initial=0))
    return sum(cells(q.swapaxes(0,j),path+((j,i),)) for i,q in enumerate(split(a.swapaxes(0,j))))

def cheb(t,k):
    b=[t*0+1,t]
    while len(b)<k:b.append(2*t*b[-1]-b[-2])
    return b[:k]

def bilinear(M,v,w):
    return sum(v[i]*q*w[j] for i,row in enumerate(M) for j,q in enumerate(row))

def angles(p):
    pol=[Poly([1]),X]
    for j in range(1,2*p):
        pol.append(((2*j+14)*X*pol[-1]-j*pol[-2])/(j+14))
    return pol[::2]

def radial(z):
    f=h=prev=Poly([])
    q=Poly([1])
    for j,k in enumerate(z):
        f+=k*q
        h+=(-1)**j*k*q
        prev,q=q,((2*j+8-16*X)*q-j*prev)/(j+8)
    return f,h

def piece(s,mid,b,terms):
    if mid<Q(7,4):v=16
    elif mid<2:v=1+48*(2-s)
    elif mid<Q(9,4):v=1+4*(2-s)
    else:v=0
    return b[0]*v+sum(w*(Q(k+1,2) if mid<2-t else int(mid<2+t))
                      for w,(t,k) in zip(b[1:],terms))

def check_radial(T,terms,z,b,G):
    f,h=radial(z)
    require(h(0)>0)
    print("Rays",ray(h(11*X)),ray(-f(Q(9,4)+11*X)))
    V=cheb(2*(X-1)/T-1,len(G[0])-1)
    D=sum(a*v for a,v in zip(G[0][0][1:],V))
    for block in G:
        k=len(V)
        D+=bilinear([row[-k:] for row in block[-k:]],V,V)/2
    E=Poly([Q((-8)**i,fac(i)) for i in range(144)])
    approx=[(2*N)*f*q for q in (E,E-E[143]*X**143)]
    cuts=sorted(set([Q(1),1+T,Q(7,4),Q(2),Q(9,4)]+[2+e*t for t,_ in terms for e in (-1,1)]))
    for l,r in zip(cuts,cuts[1:]):
        cap=Poly([])+piece(X,(l+r)/2,b,terms)
        if r<=1+T:cap-=D
        print("Radial",l,r,*[interval(cap-w,l,r) for w in approx])
    return f,h

def polyK(G,T):
    # First x=L, y=d, u=U. By symmetry we obtain a polynomial in L,d^2,U.
    k=len(G[0])-1
    p=len(G)-1
    V,W=[cheb((x+sgn*y)/T-1,k) for sgn in (1,-1)]
    D=(2+x)**2-y
    K=0
    for M,poly in zip(G,angles(p)):
        H=bilinear([row[-k:] for row in M[-k:]],V,W)
        terms=H.to_dict()
        require(all(j%2==0 and l==0 for (i,j,l) in terms))
        B=A.from_dict({(i,j//2,0):v for (i,j,l),v in terms.items()})
        K+=B*sum(poly[2*j]*(u-x)**(2*j)*D**(p-j) for j in range(poly.degree()//2+1))
    return K,D**p

def slabs(T,terms):
    cuts=sorted(set([Q(0),T,2*T,4*T,Q(1),1+2*T,1+4*T,Q(1,4)]+[t for t,k in terms]))
    for l,r in zip(cuts,cuts[1:]):
        for allowed in (False,True):
            for side in (0,1):
                def lim(U):
                    a,b=(max(Q(0),(U-1)/2),min(2*T,U/2)) if allowed else (U/2,min(2*T,U))
                    return max(a,side*T),min(b,(1+side)*T)
                c,d=lim((l+r)/2)
                if c<d:
                    a,b1=lim(l);c,d=lim(r)
                    require(a<=b1 and c<=d)
                    yield l,r,a,b1,c,d,allowed,side

def happrox(f,T):
    # Taylor approximation to H, with a uniform error on 0 <= s <= 3+4T.
    end=3+4*T
    n=214
    q=2*N*f*Poly([Q((-8)**i,fac(i)) for i in range(n+1)])
    err=2*N*sum(abs(v)*end**i for i,v in enumerate(f.coeffs()))*(8*end)**(n+1)/fac(n+1)
    @lru_cache(None)
    def upper(l,r):
        a=q(2+l+(r-l)*X).coeffs()
        # On the unit interval we can discard any tail with an absolute error bound.
        e=err
        while len(a)>1 and e+abs(a[-1])<1:
            e+=abs(a.pop())
        a[0]+=e
        # Round upwards to integers, one coefficient at a time.
        return sum((-((-int(v.p))//int(v.q)))*u**i for i,v in enumerate(a))
    return upper

def check_pairs(T,terms,f,b,G):
    K,D=polyK(G,T)
    upper=happrox(f,T)
    total=0
    for l,r,a,c,d,e,allowed,side in slabs(T,terms):
        U=l+(r-l)*u
        L=(1-u)*(a+(c-a)*x)+u*(d+(e-d)*x)
        z=y*(L if side==0 else 2*T-L)**2
        q=sum(Q(w,k) for w,(t,k) in zip(b[1:],terms) if r<=t)
        if allowed:q+=upper(l,r)-piece(2+U,2+(l+r)/2,b,terms)
        P=-K.compose(L,z,U)-D.compose(L,z,U)*q
        print("Pairs",l,r,int(allowed),side,'degrees',P.degrees(),end=" ",flush=True)
        n=cells(bernstein(P))
        print("cells",n)
        total+=n
    print("Total pair cells",total)

def check(doc):
    T=Q(doc['T'])
    z,b,G=[doc[k] for k in ('z','b','G')]
    terms=[(Q(t),k) for t,k in doc['terms']]
    require(0<T<1 and all(0<t<=min(T,Q(1,4)) and type(k)==int and k>0 for t,k in terms))
    require(len(b)==len(terms)+1 and min(b)>=0 and all(type(v)==int for v in z+b))
    k=len(G[0])-1
    require(k>=1)
    for i,block in enumerate(G):
        m=k+int(i==0)
        require(len(block)==m and all(len(row)==m and all(type(v)==int for v in row) for row in block))
        require(all(block[j][l]==block[l][j] for j in range(m) for l in range(m)))
        for j in range(1,m+1):
            require(fmpq_mat([row[:j] for row in block[:j]]).det()>0,'Gram determinant',i,j)
    print("Positive Gram blocks",len(G))
    f,h=check_radial(T,terms,z,b,G)
    check_pairs(T,terms,f,b,G)
    cost=f(0)+16*b[0]+sum(w*Q(k+1,2) for w,(_,k) in zip(b[1:],terms))+Q(G[0][0][0],2*N)
    ratio=256*cost/(fac(8)*h(0))
    print("Exact upper comparison",ratio)
    require(0<ratio<Q(doc['claim'].replace('.',''))/(10**len(doc['claim'].split('.')[1])))
    print("Lattice density <",doc['claim'])

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("partner.json")
    check(json.loads(path.read_text()))
