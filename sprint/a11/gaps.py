"""Quantitative version of geometry/check_incomplete.py with rounded slack bounds."""
from itertools import combinations
import sympy as s
import ppl
from geometry.check_cells import orbit


def check(n,edges,N,d,k):
    A=2*s.eye(n)
    for i,j in edges:A[i-1,j-1]=A[j-1,i-1]=-1
    H=A.inv()
    R=sorted(orbit(A,A.col(0)))
    assert len(R)==N
    U=set(range(N))
    coeff=[tuple(H*s.Matrix(x)) for x in R]
    pos={i for i in U if min(coeff[i])>=0}
    assert len(pos)==N//2
    gt={i:{j for j in pos if all(a<=b for a,b in zip(coeff[i],coeff[j])) and i!=j}
        for i in pos}
    theta,=[i for i in pos if not gt[i]]
    assert all(theta in gt[i] for i in pos-{theta})
    assert all(all(x==int(x) for x in row) for row in coeff)
    dot=[[int(sum(a*b for a,b in zip(x,y))) for x in R] for y in coeff]
    adj=[{j for j in U if dot[i][j]==1} for i in U]
    assert all(len(z)==d for z in adj)

    def rounds(missing,threshold=k):
        missing=set(missing)
        count=0
        while missing!=U:
            new={i for i in U-missing if len(adj[i]&missing)>=threshold}
            if not new:return None
            missing|=new
            count+=1
        return count
    close=rounds({0}|adj[0])
    pair=max(rounds({0,j},2) for j in U-{0} if dot[0][j]!=-2)
    assert close<=3 and pair<=5

    def test(mode):
        seen=set()
        leaves=[]
        values=[]
        def visit(deleted):
            if deleted in seen:return
            seen.add(deleted)
            if mode=='contact' and len(deleted)>k:
                leaves.append(0)
                return
            if mode=='hole' and rounds(deleted) is not None:
                leaves.append(rounds(deleted))
                return
            frontier={i for i in pos-deleted if gt[i]<=deleted}
            poly=ppl.C_Polyhedron(n,'universe')
            for i in range(n):poly.add_constraint(ppl.Variable(i)>=0)
            for i in frontier:
                poly.add_constraint(sum(int(t)*ppl.Variable(j) for j,t in enumerate(coeff[i]))<=1)
            assert not poly.is_empty()
            for point in poly.minimized_generators():
                assert point.is_point()
                b=s.Matrix([s.Rational(int(t),int(point.divisor())) for t in point.coefficients()])
                sq=b.dot(H*b)
                if mode=='hole':
                    if sq:values.append(sq/(2*b.dot(s.Matrix(coeff[theta]))))
                elif tuple(b)!=R[theta]:
                    values.append(sq)
            for i in frontier:visit(deleted|{i})
        visit(frozenset())
        assert leaves
        return len(seen),len(leaves),max(leaves),max(values)
    a,b=test('contact'),test('hole')
    print(n, 'closed', close, 'pair', pair, 'contact', a, 'hole', b, flush=True)
    assert a[-1]<=s.Rational(15,8)
    assert b[-1]<=s.Rational(7,8)
    assert b[-2]<=4


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],40,12,2)
    check(6,e6,72,20,4)
    check(7,e6+[(6,7)],126,32,5)
