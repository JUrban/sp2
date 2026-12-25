"""Sharp connectivity bound with equality and the local vacancy tests."""
from itertools import combinations
import sys
import sympy as s
from check_cells import orbit
from check_defect import matching

if not __debug__: raise RuntimeError("Enable assertions")
def check(n,edges,d):
    A=2*s.eye(n)
    for i,j in edges:A[i-1,j-1]=A[j-1,i-1]=-1
    H=A.inv()
    R=sorted(orbit(A,A.col(0)))
    U=set(range(len(R)))
    coeff=[tuple(H*s.Matrix(x)) for x in R]
    closed=[{j for j,x in enumerate(R) if sum(a*b for a,b in zip(x,y))>=1}
            for y in coeff]
    assert all(len(z)==d+1 for z in closed)
    def connected(T):
        seen={min(T)}
        while True:
            new=set.union(*(closed[i] for i in seen))&T
            if new==seen:return seen==T
            seen=new
    assert connected(U)
    # Fix the first root by transitivity, and vary the second.
    assert sum((s.Matrix(R[i]) for i in closed[0]-{0}),s.zeros(n,1))==d*s.Matrix(R[0])/2
    assert connected(U-closed[0])
    # Stabilizer orbits of the second root. The permutations are checked directly.
    index={x:i for i,x in enumerate(R)}
    gens=[]
    for b in coeff:
        if sum(a*t for a,t in zip(R[0],b))!=0:continue
        root=tuple(A*s.Matrix(b))
        g=[]
        for x in R:
            k=sum(a*t for a,t in zip(x,b))
            g.append(index[tuple(a-k*t for a,t in zip(x,root))])
        assert g[0]==0 and set(g)==U
        assert all({g[j] for j in closed[i]}==closed[g[i]] for i in U)
        gens.append(g)
    if "--unreduced" in sys.argv:gens=[]
    remaining=U-{0}
    bounds=[]
    while remaining:
        j=min(remaining)
        points={j}
        work=[j]
        while work:
            u=work.pop()
            for g in gens:
                if g[u] not in points:
                    points.add(g[u])
                    work.append(g[u])
        remaining-=points
        rest=closed[j]-closed[0]
        assert len(rest)>=d//2
        forced=closed[0]|closed[j]
        for x,y in combinations(sorted(U-forced),2):
            allowed=U-(closed[x]|closed[y])
            m=matching(allowed,U-forced,closed)
            bounds.append(len(forced)+m-len(allowed))
    assert min(bounds)==3*d//2-1
    # Pair of touching regular stars, with no other sites in the motif.
    zero=(0,)*n
    pair={zero,R[0]}
    def add(x,y):return tuple(a+b for a,b in zip(x,y))
    others={add(x,y) for x in pair for y in R}-pair
    # In a root lattice the squared length two vectors are precisely the roots.
    maximum=max(sum(add(x,y) in others for y in R) for x in others)
    assert maximum==min(bounds)
    assert maximum+2<len(R)
    print(n,'D  pair sites',len(others)+2,'maximum other degree',maximum)
    print(n,'D  degree',d,'tests',len(bounds),'minimum boundary',min(bounds),flush=True)

if __name__=='__main__':
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],12)
    check(6,e6,20)
    check(7,e6+[(6,7)],32)
