"""Infinitesimal rigidity of a centered root configuration via one modular rank."""
from itertools import combinations
from flint import nmod_mat
import sympy as s
from check_cells import orbit

def check(n,edges):
    A=2*s.eye(n)
    for i,j in edges:A[i-1,j-1]=A[j-1,i-1]=-1
    H=A.inv()
    R=sorted(orbit(A,A.col(0)))
    # Coordinates are pairings with simple roots, velocities in simple-root basis.
    coeff=[tuple(H*s.Matrix(x)) for x in R]
    contacts=[(i,j) for i,j in combinations(range(len(R)),2)
              if sum(a*b for a,b in zip(coeff[i],R[j]))==1]
    d=2*len(contacts)//len(R)
    for i in range(len(R)):
        closed=[j for j in range(len(R)) if (min(i,j),max(i,j)) in contacts]
        assert len(closed)==d
        assert all(2*sum(R[j][a] for j in closed)==d*R[i][a] for a in range(n))
    count=len(R)+len(contacts)
    mat=nmod_mat(count,n*len(R),1009)
    for i,r in enumerate(R):
        for a,x in enumerate(r):mat[i,n*i+a]=int(x)
    for row,(i,j) in enumerate(contacts,len(R)):
        for a,(x,y) in enumerate(zip(R[i],R[j])):
            mat[row,n*i+a]=int(x-y)
            mat[row,n*j+a]=int(y-x)
    rank=mat.rank()
    print(n,'D',count,'constraints,',n*len(R),'variables, rank',rank,
          'nullity',n*len(R)-rank,flush=True)
    assert rank==n*len(R)-n*(n-1)//2

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)])
    check(6,e6)
    check(7,e6+[(6,7)])
