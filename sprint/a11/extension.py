"""Finite shell, chamber and hole checks for one more missing neighbor."""
from itertools import combinations
from collections import Counter
import sympy as s
import ppl
from geometry.check_cells import orbit


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def generators(n, lower=(), upper=(), chamber=False, perp=None):
    """Inequalities a.b >= 1 for lower, <= 1 for upper. All rows integral."""
    p=ppl.C_Polyhedron(n,'universe')
    def form(a):
        assert len(a)==n and all(int(t)==t for t in a)
        return sum(int(t)*ppl.Variable(j) for j,t in enumerate(a))
    if chamber:
        for i in range(n):
            p.add_constraint(ppl.Variable(i)>=0)
    if perp is not None:p.add_constraint(form(perp)==0)
    for a in lower:p.add_constraint(form(a)>=1)
    for a in upper:p.add_constraint(form(a)<=1)
    assert not p.is_empty()
    vertices=[]
    unbounded=False
    for g in p.minimized_generators():
        if g.is_point():
            vertices.append(tuple(s.Rational(int(t),int(g.divisor())) for t in g.coefficients()))
        else:unbounded=True
    assert vertices
    return vertices,unbounded


def check(n,edges,N,d,k,cross,deep):
    A=2*s.eye(n)
    for i,j in edges:A[i-1,j-1]=A[j-1,i-1]=-1
    H=A.inv()
    def ip(x,y):
        return dot(x,H*s.Matrix(y))
    def sq(x):return ip(x,x)
    R=sorted(orbit(A,A.col(0)))
    assert len(R)==N
    U=frozenset(range(N))
    index={r:i for i,r in enumerate(R)}
    coeff=[tuple(H*s.Matrix(x)) for x in R]
    assert all(t.is_Integer for c in coeff for t in c)
    coeff=[tuple(map(int,c)) for c in coeff]
    pair=[[int(dot(x,y)) for x in R] for y in coeff]
    adj=[{j for j in U if pair[i][j]==1} for i in U]
    assert all(len(z)==d for z in adj)
    pos=frozenset(i for i in U if min(coeff[i])>=0)
    assert len(pos)==N//2
    gt={i:{j for j in pos if all(a<=b for a,b in zip(coeff[i],coeff[j])) and i!=j}
        for i in pos}
    theta,=[i for i in pos if not gt[i]]
    assert all(theta in gt[i] for i in pos-{theta})

    def spread(marked):
        S=set(marked)
        while S!=U:
            more={i for i in U-S if len(adj[i]&S)>=k}
            if not more:break
            S|=more
        return frozenset(S)
    assert spread({0}|adj[0])==U

    # Generating comparison lists after deleting whole pairs, up to k omissions
    # and one extra mismatch. The reverse edge in D5 needs only one lost pair.
    reflections=[[index[tuple(b-pair[i][j]*a for a,b in zip(R[i],R[j]))]
                  for j in range(N)] for i in range(N)]
    pairs={tuple(sorted((i,index[sub(R[0],R[i])]))) for i in adj[0]}
    assert 2*len(pairs)==d
    cases=0
    for lost in combinations(sorted(pairs),1 if n==5 else (k+1)//2):
        found={0}|{i for i,j in pairs-set(lost)}
        while found!=U:
            more={reflections[i][j] for i in found for j in found}-found
            assert more
            found|=more
        cases+=1

    # Contact test for one omitted clique in the dominant chamber.
    def extra_contact(D):
        assert len(D)==k and all(j in adj[i] for i,j in combinations(D,2))
        V,unbounded=generators(n,[coeff[i] for i in D],[coeff[i] for i in U-D])
        assert not unbounded
        V=[(sq(x),x) for x in V]
        # Vertex list for the image of the lifted simplex cut by sum a_i |x_i|^2 >= 2.
        W=set(x for a,x in V if a>=2)
        for a,x in V:
            for b,y in V:
                if a<2<b:
                    W.add(tuple(((b-2)*t+(2-a)*u)/(b-a) for t,u in zip(x,y)))
        for x in W:
            for y in W:
                q=ip(x,y)
                assert q>1 or (q==1 and x in index and y in index)
        return len(W)

    def deep_set(v):
        return frozenset(i for i in U if dot(coeff[i],v)==1)
    def cross_set(v):
        return frozenset(i for i in U if dot(coeff[i],v)>1)
    deep_sets={deep_set(v) for v in deep}
    cross_dirs=set()
    if cross is not None:
        assert sq(cross)==4 and all(t.is_Integer for t in H*s.Matrix(cross))
        cross_dirs.add(cross)
        assert len(cross_set(cross))==2*n-4

    def chamber(mode):
        seen=set()
        records=Counter()
        def visit(D):
            if D in seen:return
            seen.add(D)
            if mode=='contact':
                if len(D)>k:return
            elif spread(D)==U:return
            frontier={i for i in pos-D if gt[i]<=D}
            V,unbounded=generators(n,upper=[coeff[i] for i in frontier],chamber=True)
            if mode=='contact':
                assert not unbounded
                if any(sq(x)>=2 and x not in index for x in V):
                    records[extra_contact(D)]+=1
            else:
                bad=[x for x in V if sq(x)>0 and sq(x)>=2*dot(coeff[theta],x)]
                if bad or unbounded:
                    if not unbounded and len(bad)==1 and bad[0] in cross_dirs:
                        assert sq(bad[0])==2*dot(coeff[theta],bad[0])
                        records['cross bound']+=1
                    else:
                        assert any(D<=X<=spread(D) for X in deep_sets)
                        assert len(D)>2*n-4
                        records['deep']+=1
            for i in frontier:visit(D|{i})
        visit(frozenset())
        return len(seen),dict(records)
    print(n, 'reflection cases', cases, 'contact', chamber('contact'),
          'hole', chamber('hole'), flush=True)

    def polar_sq(v,S):
        a=tuple(A.det()*H*s.Matrix(v))
        V,unbounded=generators(n,upper=[coeff[i] for i in S],perp=a)
        assert not unbounded
        return max(map(sq,V))

    # Orbit maps must be injective so that a mark set identifies its direction.
    classes=[]
    if cross is not None:
        vectors=orbit(A,s.Matrix(cross))
        table={cross_set(v):v for v in vectors}
        assert len(table)==len(vectors)
        classes.append(('cross',cross_set(cross),table))
    for j,v in enumerate(deep):
        X=deep_set(v)
        vectors=orbit(A,s.Matrix(v))
        table={deep_set(u):u for u in vectors}
        assert len(table)==len(vectors)
        classes.append(('deep'+str(j),X,table))
        perp={i for i in U if dot(coeff[i],v)==0}
        radii=polar_sq(v,perp),polar_sq(v,X)
        assert radii[0]<=s.Rational(5,4) and radii[1]<=4
        assert sq(v)=={5:1,6:s.Rational(4,3)}[n]
        # Cluster about v. At every vertex the incident directions are exactly
        # the corresponding orientation of the same deep mark set.
        C={sub(v,u) for u in vectors}
        assert len(C)=={5:10,6:27}[n]
        assert all(t.is_Integer for c in C for t in H*s.Matrix(c))
        for c in C:
            assert {index[sub(z,c)] for z in C if sub(z,c) in index}==deep_set(sub(v,c))
        zero=(0,)*n
        removed={zero}|{R[i] for i in X}
        assert removed<=C
        while removed!=C:
            more={z for z in C-removed if sum(sub(z,p) in index for p in removed)>k}
            assert more
            removed|=more
        print(n, 'deep', j, 'cluster', len(C), 'perpendicular polar radii squared',
              tuple(map(str,radii)), flush=True)

    for label,D,table in classes:
        print(n, label, 'orbit', len(table), end=' ')
        for other,E0,others in classes:
            compatible=0
            for E,u in others.items():
                if spread(D|E)==U:continue
                compatible+=1
                if label=='cross' and other=='cross':
                    if ip(table[D],u)<=0:
                        assert all(a==-b for a,b in zip(table[D],u))
                        assert all(spread(D|E|{i})==U for i in U-(D|E))
                elif label=='cross':
                    assert D<=E
                elif other=='cross':
                    assert E<=D
                else:
                    assert D==E and table[D]==u
            print('with', other, compatible, end=' ')
        print(flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],40,12,3,None,[(1,0,0,0,0)])
    check(6,e6,72,20,5,(1,0,0,0,0,1),[(1,0,0,0,0,0),(0,0,0,0,0,1)])
    check(7,e6+[(6,7)],126,32,6,(0,0,0,0,0,1,0),[])
