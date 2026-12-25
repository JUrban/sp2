"""Exact finite tests for the root-neighbor thresholds using SymPy and PPL."""
from itertools import combinations
import sympy as s
import ppl
from check_cells import orbit

if not __debug__: raise RuntimeError("Enable assertions")
def add(p,q): return tuple(a+b for a,b in zip(p,q))
def sub(p,q): return tuple(a-b for a,b in zip(p,q))

def check(n,edges,N,incident,k,move):
    A=2*s.eye(n)
    for i,j in edges:A[i-1,j-1]=A[j-1,i-1]=-1
    H=A.inv()
    det=int(A.det())
    M=[[int(e) for e in row] for row in (det*H).tolist()]
    assert s.Matrix(M)==det*H
    def dot(p,q):
        return s.Rational(sum(a*sum(b*c for b,c in zip(row,q)) for a,row in zip(p,M)),det)
    O=(0,)*n
    v=tuple(s.eye(n).col(n-1))
    G=dot(v,v)
    R=orbit(A,A.col(0))
    assert len(R)==N and 1<G<2
    # Propagate the common part at one root by closing under root reflections.
    r=tuple(A.col(0))
    found={sub(p,r) for p in R|{O} if sub(p,r) in R}
    initial=len(found)
    work=list(found)
    while work:
        x=work.pop()
        for y in tuple(found):
            z=sub(y,tuple(t*dot(x,y) for t in x))
            if z not in found:
                found.add(z)
                work.append(z)
    assert found==R
    X=sorted(r for r in R if dot(r,v)==1)
    assert len(X)==incident
    assert all(dot(p,q) in (0,1) for p,q in combinations(X,2))
    # In 7D at most six mutually adjacent incident roots are possible.
    if n==7:
        assert (s.ones(n)+s.eye(n)).inv().applyfunc(s.simplify)==s.eye(n)-s.ones(n)/8
        assert G!=s.Rational(n,n+1)
    # Simple reflections fixing v act on the alternatives we need to test.
    gens=[]
    for i in range(n-1):
        col=tuple(A.col(i))
        gens.append([X.index(sub(x,tuple(x[i]*z for z in col))) for x in X])
    def block(pair):
        seen={pair}
        work=[pair]
        while work:
            u=work.pop()
            for g in gens:
                b=tuple(sorted(g[j] for j in u))
                if b not in seen:
                    seen.add(b)
                    work.append(b)
        return seen
    remaining={p for p in combinations(range(len(X)),min(k,2))
               if n!=7 or dot(X[p[0]],X[p[1]])==0}
    assert remaining
    print(f'{n}D  initial={initial}  closure={len(found)}  incident={len(X)}  '
          f'threshold={N-incident+k}',flush=True)
    while remaining:
        pair=min(remaining)
        image=block(pair)
        assert image<=remaining
        remaining-=image
        sites=R|{O}|{add(X[i],r) for i in pair for r in R}
        nearest={x for x in sites if dot(sub(x,v),sub(x,v))==G}
        # Dual coordinates. The polar is y dot (z-v) <= 1 for every nearest z.
        poly=ppl.C_Polyhedron(n,'universe')
        for z in sorted(nearest):
            a=s.Matrix(M)*s.Matrix(sub(z,v))
            poly.add_constraint(sum(int(t)*ppl.Variable(i) for i,t in enumerate(a))<=det)
        assert not poly.is_empty() and poly.is_bounded()
        values=[]
        for point in poly.minimized_generators():
            assert point.is_point()
            q=tuple(s.Rational(int(t),int(point.divisor())) for t in point.coefficients())
            values.append(dot(q,q))
        assert values and max(values)<=G/(G-1)**2
        print(f'  indices={pair}  orbit={len(image)}  sites={len(nearest)}  '
              f'polar vertices={len(values)}  max norm^2={max(values)}',flush=True)
    # A finite union of translates suffices for the counterexamples.
    regular=R-set(X[k-1:])
    assert len(regular)==N-incident+k-1
    if n==7:assert all(dot(p,q)==1 for p,q in combinations(X[:6],2))
    sites={add(p,q) for p in regular|{O} for q in R|{O}}
    # All sites are lattice vectors. This lattice is even and positive definite.
    for z in R:
        assert all(t.is_Integer for t in H*s.Matrix(z))
    y=add(v,tuple(t*s.Rational(3,5) for t in move))
    gap=min(dot(sub(y,z),sub(y,z)) for z in sites)
    slack=G-dot(sub(y,v),sub(y,v))
    assert gap>=2 and slack>0
    print(f'  witness with {len(regular)} regular neighbors  sites={len(sites)}  '
          f'min distance^2={gap}  cut slack={slack}',flush=True)

if __name__=='__main__':
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],40,10,1,[0,0,0,0,1])
    check(6,e6,72,16,2,[1,1,-1,0,0,1])
    check(7,e6+[(6,7)],126,27,7,[2,0,-1,0,0,0,1])
