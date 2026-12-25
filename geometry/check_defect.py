"""Finite tests for regular contacts at a nonregular site."""
from itertools import combinations
import sympy as s
import ppl
from check_cells import orbit

if not __debug__: raise RuntimeError("Enable assertions")
Q=s.Rational

def polynomial(n,G):
    t=s.Symbol("t")
    f=s.Poly((1+t)*(t+Q(2,5))**2*(t-1+1/G),t)
    rem=f
    for j in range(4,0,-1):
        p=s.Poly(s.gegenbauer(j,Q(n-2,2),t),t,domain=s.QQ)
        c=rem.nth(j)/p.LC()
        assert c>=0
        rem=rem-p.mul_ground(c)
    assert rem.degree()==0 and rem.LC()>0
    return (f.eval(1)+(n-1)*f.eval(Q(1,2)))/rem.LC()

def matching(C,outside,closed):
    # Link possible members of C to distinct forced sites beyond the seed.
    links={i:sorted(closed[i]&outside) for i in C}
    owner={}
    def augment(i,seen):
        for j in links[i]:
            if j in seen:continue
            seen.add(j)
            if j not in owner or augment(owner[j],seen):
                owner[j]=i
                return True
        return False
    for i in C:augment(i,set())
    # Only feasibility, not optimality, is needed.
    assert len(set(owner.values()))==len(owner)
    assert all(j in outside and i in C and j in closed[i] for j,i in owner.items())
    return len(owner)

def check(n,edges,N,K,delta):
    A=2*s.eye(n)
    for i,j in edges:A[i-1,j-1]=A[j-1,i-1]=-1
    H=A.inv()
    R=sorted(orbit(A,A.col(0)))
    assert len(R)==N
    U=set(range(N))
    # Coefficients in the simple root basis.
    coeff=[tuple(H*s.Matrix(x)) for x in R]
    pos={i for i in U if min(coeff[i])>=0}
    assert len(pos)==N//2
    gt={i:{j for j in pos if all(a<=b for a,b in zip(coeff[i],coeff[j])) and i!=j}
        for i in pos}
    closed=[{j for j,x in enumerate(R) if sum(a*b for a,b in zip(x,y))>=1}
            for y in coeff]
    assert len(set(map(frozenset,closed)))==N
    size=len(closed[0])
    assert all(len(z)==size for z in closed)
    G=H[-1,-1]
    cap=polynomial(n,G)
    assert max(cap,K-delta)<=N-size
    seen=set()
    table=[]
    def visit(deleted):
        if deleted in seen:return
        seen.add(deleted)
        frontier=sorted(i for i in pos-deleted if gt[i]<=deleted)
        poly=ppl.C_Polyhedron(n,'universe')
        for i in range(n):poly.add_constraint(ppl.Variable(i)>=0)
        for i in frontier:
            poly.add_constraint(sum(int(t)*ppl.Variable(j) for j,t in enumerate(coeff[i]))<=1)
        # Could a nonroot of squared norm two remain?
        possible=False
        for point in poly.minimized_generators():
            if not point.is_point():
                possible=True
                break
            b=s.Matrix([Q(int(t),int(point.divisor())) for t in point.coefficients()])
            sq=b.dot(H*b)
            if sq>2 or (sq==2 and tuple(b) not in R):
                possible=True
                break
        if not possible:
            for i in frontier: visit(deleted|{i})
            return
        allowed=U-set().union(*(closed[i] for i in deleted))
        margins=[]
        for i,j in combinations(sorted(allowed),2):
            if j in closed[i]:continue
            forced=closed[i]|closed[j]
            m=matching(allowed,U-forced,closed)
            margins.append(len(forced)+m-len(allowed))
        assert min(margins)>=delta
        table.append((len(deleted),len(allowed),len(margins),min(margins)))
    visit(frozenset())
    assert table
    print(f'{n}D  clique bound={cap}  states={len(seen)}  '
          f'outside-root bound={K-delta}  sharp={N-size}')
    for row in sorted(table):print('  deleted, allowed, pairs, boundary:',*row)

if __name__=='__main__':
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],40,45,18)
    check(6,e6,72,78,34)
    check(7,e6+[(6,7)],126,135,56)
