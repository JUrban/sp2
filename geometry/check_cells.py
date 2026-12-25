"""Finite exact checks for root-cells.md. Use Python 3 and SymPy."""
from itertools import combinations
import sympy as s

def orbit(A, start):
    """Weyl orbit of a vector given by its pairings with the simple roots."""
    seen = {tuple(start)}
    stack = list(seen)
    while stack:
        x = stack.pop()
        for i,k in enumerate(x):
            if k:
                z = tuple(a-k*b for a,b in zip(x,A.col(i)))
                if z not in seen:
                    seen.add(z)
                    stack.append(z)
    return seen

def check(n,edges,m,det,roots,expected_deep,expected_ratio):
    A=2*s.eye(n)
    for i,j in edges:
        A[i-1,j-1]=A[j-1,i-1]=-1
    assert A.is_positive_definite and A.det()==det
    H=A.inv()
    R=orbit(A,A.col(0))
    assert len(R)==roots and tuple(A*s.Matrix(m)) in R
    for b in R:
        c=H*s.Matrix(b)
        assert all(t.is_Integer and t<=a for t,a in zip(c,m))
        assert c.dot(s.Matrix(b))==2
    D=s.diag(*m).inv()
    G=D*H*D
    deep=[i for i in range(n) if G[i,i]>1]
    assert all(G[i,j]<=1 for i in range(n) for j in range(n) if i!=j)
    assert all(G[i,k]+G[j,k]<=2 for i,j in combinations(deep,2) for k in range(n))
    fraction=s.Integer(1)
    added=set()
    for i in deep:
        g=G[i,i]
        fraction-=(g-1)**n/(g*s.prod(g-G[i,j] for j in range(n) if j!=i))
        added.update(orbit(A,2*D.col(i)/g))
    assert len(added)==expected_deep and fraction==expected_ratio
    def sq(x): return (H*x).dot(x)
    Y=list(map(s.Matrix,added))
    norm={sq(x) for x in Y}
    assert len(norm)==1 and min(norm)>2
    gap=min(sq(x-y) for x,y in combinations(Y,2))
    assert gap>=2
    print(f'{n}D |R|={len(R)} deep={[i+1 for i in deep]} added={len(Y)} '
          f'norm^2={min(norm)} min pair d^2={gap} vol ratio={fraction} '
          f'unit-ball cell volume={fraction*s.sqrt(det*2**n)}')

if __name__=='__main__':
    assert __debug__
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],[1,2,2,1,1],4,40,32,s.Rational(89,90))
    check(6,e6,[1,2,2,3,2,1],3,72,54,s.Rational(59,60))
    check(7,e6+[(6,7)],[2,2,3,4,3,2,1],2,126,56,s.Rational(29,30))
