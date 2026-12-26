"""Recompute E6/E7 overlap faces in coordinates of simple-root pairings."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
import ppl
import sympy as sy

if not __debug__: raise RuntimeError('Assertions required')


def dot(u,v):return sum(x*y for x,y in zip(u,v))
def mul(A,u):return tuple(dot(row,u) for row in A)
def sub(u,v,t):return tuple(a-t*b for a,b in zip(u,v))
def orbit(seed,gens):
    seen={seed}
    queue=[seed]
    for T in queue:
        for sigma in gens:
            S=frozenset(sigma[i] for i in T)
            if S not in seen:
                queue.append(S)
                seen.add(S)
    return seen


class Graph:
    def __init__(self,n):
        self.n=n
        G=[[2*int(i==j) for j in range(n)] for i in range(n)]
        for i,j in [(0,2),(1,3)]+[(k,k+1) for k in range(2,n-1)]:
            G[i][j]=G[j][i]=-1
        self.dual=[[F(x) for x in row] for row in sy.Matrix(G).inv().tolist()]
        assert sum(abs(a) for row in self.dual for a in row)==(78 if n==6 else F(399,2))
        # Simple coefficients of the physical roots.
        R=self.R=[tuple(int(i==j) for j in range(n)) for i in range(n)]
        seen=set(R)
        for r in R:
            assert dot(r,mul(G,r))==2
            for i,t in enumerate(mul(G,r)):
                y=sub(r,R[i],t)
                if y not in seen:
                    seen.add(y)
                    R.append(y)
        assert len(R)==(72 if n==6 else 126)
        ids={x:i for i,x in enumerate(R)}
        self.I=I=set(range(len(R)))
        self.A=[]
        self.ref=[]
        for i,r in enumerate(R):
            H=[dot(mul(G,r),s) for s in R]
            self.A.append({j for j,t in enumerate(H) if t==1})
            sigma=[ids[sub(s,r,t)] for s,t in zip(R,H)]
            self.ref.append(sigma)
            assert set(sigma)==I
        assert len(orbit(frozenset([0]),self.ref))==len(R)
        self.C=[S|{i} for i,S in enumerate(self.A)]
        self.K=[sigma for sigma in self.ref if sigma[0]==0]
        self.d=20 if n==6 else 32
        assert all(len(S)==self.d for S in self.A)
        assert len(orbit(frozenset([next(iter(self.A[0]))]),self.K))==self.d

    def representatives(self,starts,fix=None):
        gens=self.K if fix is None else [p for p in self.ref if all(p[i]==i for i in fix)]
        choices=set(map(frozenset,starts))
        while choices:
            T=min(choices,key=lambda X:tuple(sorted(X)))
            choices-=orbit(T,gens)
            yield T

    def face(self,T,threshold):
        # x_i = 4 times the pairing of the physical vector with simple root i.
        # Unlike a Cartesian box, we bound these independent pairings by 9.
        c=F(2) if self.n==6 else F(8,3)
        E=set.union(*(self.C[i] for i in T))-T
        X=[ppl.Variable(i) for i in range(self.n)]
        P=ppl.C_Polyhedron(self.n,'universe')
        for x in X:
            P.add_constraint(x<=9)
            P.add_constraint(x>=-9)
        for i in T|E:
            b=c if i in T else F(4)
            P.add_constraint(sum(t*x for t,x in zip(self.R[i],X))*b.denominator<=b.numerator)
        V=[]
        maxden=0
        for g in P.minimized_generators():
            assert g.is_point()
            q=int(g.divisor())
            maxden=max(maxden,q)
            z=tuple(map(int,g.coefficients()))
            active=frozenset(i for i in E if dot(z,self.R[i])==4*q)
            V.append((active,tuple(F(a,q) for a in z)))
        assert maxden<=10**6
        overlap=max(len(A) for A,v in V)
        print('Initial',len(T),'boundary',len(E),'max overlap',overlap,
              'vertices',len(V),'max denom',maxden,flush=True)
        def tocoef(x):return tuple(a/4 for a in mul(self.dual,x))
        if self.n==7 and len(T)==3 and len(E) in (56,62):
            strong=[(A,w) for A,w in V if len(A)>=len(E)+30-71]
            if len(E)==62:
                assert len(strong)==len({A for A,w in strong})==12
                assert all(len(A)==21 and dot(tocoef(w),w)==16 for A,w in strong)
            else:
                faces={A for A,w in strong}
                assert len(faces)==14 and all(len(A)==16 for A in faces)
                assert all(len(A&B)<=8 for A,B in combinations(faces,2))
                points={}
                for A in faces:
                    group=[w for B,w in strong if A==B]
                    u,=[w for w in group if dot(tocoef(w),w)==8]
                    assert all(dot(tocoef(u),w)>=8 for w in group)
                    points[A]=u
                for A,B in combinations(faces,2):
                    t=dot(tocoef(points[A]),points[B])
                    assert abs(t-4)>1 or (t==4 and len(A|B)==27)
        if threshold:
            faces={A for A,v in V if len(A)>=threshold}
            assert len(faces)==12
            assert all(len(A&B)<threshold for A,B in combinations(faces,2))
            U={}
            for A in faces:
                group=[v for B,v in V if A==B]
                u,=[v for v in group if dot(tocoef(v),v)==8]
                a=tocoef(u)
                assert all(dot(a,w)>=8 for w in group)
                if len(T)==1:
                    assert u[0]==c
                else:
                    extra=9 if self.n==6 else 12
                    assert len(A)==(10 if self.n==6 else 16)
                    assert all(dot(a,w)<=-2 for B,w in V if len(B-A)>=extra)
                U[A]=u
            if len(T)==1:
                angles=Counter(dot(tocoef(u),v) for u,v in combinations(U.values(),2))
                assert all(abs(t-c)>=1 or t==c for t in angles)
                if self.n==6:
                    assert all(len(A)==10 for A in U)
                    assert all((dot(tocoef(U[A]),U[B]),len(A&B)) in
                               {(F(2),6),(F(-1),4),(F(-7),0)} for A,B in combinations(U,2))
                    assert all(t<=-1 or t==2 for t in angles)
                    assert all(any(dot(tocoef(u),v)!=2 for u,v in combinations(C,2))
                               for C in combinations(U.values(),3))
                else:
                    assert max(angles)==F(8,9)
                    assert all(len(A)==16 for A in U)
                    assert all((dot(tocoef(U[A]),U[B]),len(A&B)) in
                               {(F(8,9),8),(F(-56,9),0)} for A,B in combinations(U,2))
                    assert all(len(A&B&C)==4 for A,B,C in combinations(U,3)
                               if min(len(A&B),len(A&C),len(B&C))==8)
                print('Singleton face products',sorted((str(k),v) for k,v in angles.items()))
            print('Tight face sizes',sorted(Counter(map(len,faces)).items()),flush=True)
        return len(E),overlap


def verify(n):
    s=Graph(n)
    print('Dimension',n)
    for k in [1,2,3]:
        cases=s.representatives([(0,)+tail for tail in combinations(s.A[0],k-1)])
        for T in cases:
            threshold={(6,1):7,(6,2):10,(7,1):9}.get((n,k))
            b,o=s.face(T,threshold)
            if k==2:assert (b,o)==((29,10) if n==6 else (47,16))
            if k==3:assert b-1+s.d-3-o>(39 if n==6 else 64)


if __name__=='__main__':
    verify(6)
    verify(7)
