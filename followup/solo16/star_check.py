"""Exact comparison using a separate budget for classes with a unique short line."""
from partner_check import (Q,Poly,N,X,u,fac,comb,require,fmpq_mat,cheb,bilinear,radial,
    ray,interval,polyK,happrox,slabs,bernstein,cells)
import sys,json
from pathlib import Path
from fractions import Fraction

def profile(t,c):
    return sum(comb(len(c)-1,j)*a*t**j*(1-t)**(len(c)-1-j) for j,a in enumerate(c))

def check(obj,relation=None):
    T,tau=Q(obj['T']),Q(obj['tau'])
    z,G=obj['z'],obj['G']
    C,w0,h,*c=obj['b']
    chi=obj['chi']
    require(0<tau<=T and T+tau<=1 and T<1)
    require(min(C,w0,h)>0 and all(type(a)==int for a in obj['b']+z+chi))
    require(len(chi)>1 and chi[0]>0 and min(chi)>=0 and max(chi)<=chi[0])
    def weight(s):return profile((s-2)/tau,chi)/chi[0]
    def w(s):return profile(1+(s-2)/tau,c)
    # Maximize the concave quadratic at nonnegative integers.
    n=1+max(max(c),w0)//h
    for m in range(1,n+1):require(m*w0-comb(m,2)*h<=C)
    print("Maximum count needed",n)
    k=len(G[0])-1
    require(k>=1)
    for i,block in enumerate(G):
        m=k+int(i==0)
        require(len(block)==m and all(len(row)==m and all(type(v)==int for v in row) for row in block))
        require(all(block[j][l]==block[l][j] for j in range(m) for l in range(m)))
        for j in range(1,m+1):
            require(fmpq_mat([row[:j] for row in block[:j]]).det()>0,'Gram determinant',i,j)
    print("Positive Gram blocks",len(G))
    f,F=radial(z)
    require(F(0)>0)
    print("Rays",ray(F(11*X)),ray(-f(2+tau+11*X)))
    V=cheb(2*(X-1)/T-1,k)
    D=sum(a*v for a,v in zip(G[0][0][1:],V))
    for block in G:D+=bilinear([row[-k:] for row in block[-k:]],V,V)/2
    E=Poly([Q((-8)**i,fac(i)) for i in range(154)])
    approx=[(2*N)*f*q for q in (E,E-E[153]*X**153)]
    def test(cap,l,r):
        if l==r:return
        print("Radial",l,r,*[interval(cap-j,l,r) for j in approx])
    test(C-D,Q(1),1+T)
    test(C,1+T,2-tau)
    for m in range(n+1):test(C-m*w(X)+comb(m,2)*h,2-tau,Q(2))
    test(w0*weight(X),Q(2),2+tau)
    if relation:relation.radial(test,C)
    K,S=polyK(G,T)
    upper=happrox(f,T)
    total=0
    from partner_check import x,y
    regions=relation.regions() if relation else ((*v,None) for v in slabs(T,[(tau,1)]))
    for l,r,a,c1,d,e,allowed,side,adjust in regions:
        U=l+(r-l)*u
        L=(1-u)*(a+(c1-a)*x)+u*(d+(e-d)*x)
        sep=y*(L if side==0 else 2*T-L)**2
        q=upper(l,r) if allowed else 0
        if r<=tau:
            a,b=2+2*L-U,2+U
            q+=weight(b)*(-w(a) if allowed else h*weight(a))
        if adjust:q+=adjust(2+2*L-U)
        P=-K.compose(L,sep,U)-S.compose(L,sep,U)*q
        print("Pairs",l,r,int(allowed),side,'degrees',P.degrees(),end=" ",flush=True)
        j=cells(bernstein(P))
        print("cells",j)
        total+=j
    print("Total pair cells",total)
    ratio=256*(f(0)+C+Q(G[0][0][0],2*N))/(fac(8)*F(0))
    print("Exact upper comparison",ratio)
    require(0<ratio<Q(str(Fraction(obj['claim']))))
    print("Lattice density <",obj['claim'])

if __name__=="__main__":
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("star.json")
    check(json.loads(path.read_text()))
