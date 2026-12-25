"""Finite shell tests for the incomplete-star theorem. Use Python with assertions."""
from itertools import combinations
import sympy as s
import ppl
from check_cells import orbit

if not __debug__:
    raise RuntimeError("Enable assertions")

def check(n,edges,N,d,k):
    A=2*s.eye(n)
    for i,j in edges:A[i-1,j-1]=A[j-1,i-1]=-1
    H=A.inv()
    R=sorted(orbit(A,A.col(0)))
    assert len(R)==N
    U=set(range(N))
    index={r:i for i,r in enumerate(R)}
    coeff=[tuple(H*s.Matrix(x)) for x in R]
    pos={i for i in U if min(coeff[i])>=0}
    assert len(pos)==N//2
    gt={i:{j for j in pos if all(a<=b for a,b in zip(coeff[i],coeff[j])) and i!=j}
        for i in pos}
    theta,=[i for i in pos if not gt[i]]
    assert all(theta in gt[i] for i in pos-{theta})
    dot=[[int(sum(a*b for a,b in zip(x,y))) for x in R] for y in coeff]
    assert all(all(x==int(x) for x in row) for row in coeff)
    adj=[{j for j in U if dot[i][j]==1} for i in U]
    assert all(len(z)==d for z in adj)
    reflections=[[index[tuple(b-dot[i][j]*a for a,b in zip(R[i],R[j]))]
                  for j in range(N)] for i in range(N)]
    # Retain r and at least one member of each of the surviving pairs.
    pairs=set()
    for i in adj[0]:
        j=index[tuple(a-b for a,b in zip(R[0],R[i]))]
        assert j in adj[0] and i!=j
        pairs.add(tuple(sorted((i,j))))
    assert len(pairs)*2==d
    cases=0
    for lost in combinations(sorted(pairs),k//2):
        found={0}|{i for i,j in pairs-set(lost)}
        while found!=U:
            new={reflections[i][j] for i in found for j in found}
            assert new-found
            found|=new
        cases+=1

    def spreads(missing):
        # The vacant shell center is already one missing neighbor.
        missing=set(missing)
        while missing!=U:
            new={i for i in U-missing if len(adj[i]&missing)>=k}
            if not new:return False
            missing|=new
        return True
    assert spreads({0}|adj[0])

    def test(mode):
        seen=set()
        leaves=[]
        def visit(deleted):
            if deleted in seen:return
            seen.add(deleted)
            if mode=='contact' and len(deleted)>k:
                leaves.append(len(deleted))
                return
            if mode=='hole' and spreads(deleted):
                leaves.append(len(deleted))
                return
            frontier={i for i in pos-deleted if gt[i]<=deleted}
            poly=ppl.C_Polyhedron(n,'universe')
            for i in range(n):poly.add_constraint(ppl.Variable(i)>=0)
            for i in frontier:
                poly.add_constraint(sum(int(t)*ppl.Variable(j) for j,t in enumerate(coeff[i]))<=1)
            assert not poly.is_empty()
            for point in poly.minimized_generators():
                assert point.is_point(),(n,mode,len(deleted),'unbounded')
                b=s.Matrix([s.Rational(int(t),int(point.divisor())) for t in point.coefficients()])
                sq=b.dot(H*b)
                if mode=='hole':
                    assert sq==0 or sq<2*b.dot(s.Matrix(coeff[theta])), (n,mode,deleted,b)
                else:
                    assert sq<2 or (sq==2 and tuple(b) in R), (n,mode,deleted,b)
            for i in frontier:visit(deleted|{i})
        visit(frozenset())
        assert leaves
        return len(seen),len(leaves),max(leaves)
    print(n,'D  missing',k,' reflection cases',cases,
          ' contact states/leaves/max',test('contact'),
          ' hole states/leaves/max',test('hole'),flush=True)

if __name__=='__main__':
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],40,12,2)
    check(6,e6,72,20,4)
    check(7,e6+[(6,7)],126,32,5)
