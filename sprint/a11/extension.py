"""Finite shell, chamber and hole checks for two or three more missing neighbors."""
from itertools import combinations
from collections import Counter
import sympy as s
import ppl
from geometry.check_cells import orbit


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def generators(n, lower=(), upper=(), chamber=False):
    """Inequalities a.b >= 1 for lower, <= 1 for upper. All rows integral."""
    p=ppl.C_Polyhedron(n,'universe')
    def form(a):
        assert len(a)==n and all(int(t)==t for t in a)
        return sum(int(t)*ppl.Variable(j) for j,t in enumerate(a))
    if chamber:
        for i in range(n):
            p.add_constraint(ppl.Variable(i)>=0)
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

    # Comparison lists after deleting 1, 3 or 5 whole pairs respectively.
    reflections=[[index[tuple(b-pair[i][j]*a for a,b in zip(R[i],R[j]))]
                  for j in range(N)] for i in range(N)]
    pairs={tuple(sorted((i,index[sub(R[0],R[i])]))) for i in adj[0]}
    assert 2*len(pairs)==d
    cases=0
    for lost in combinations(sorted(pairs),{5:1,6:3,7:5}[n]):
        found={0}|{i for i,j in pairs-set(lost)}
        while found!=U:
            more={reflections[i][j] for i in found for j in found}-found
            assert more
            found|=more
        cases+=1

    def cut(V):
        # Image of a simplex cut by sum_i a_i t_i >= 0 given (t_i,x_i) in V.
        W=set(x for a,x in V if a>=0)
        for a,x in V:
            for b,y in V:
                if a<0<b:
                    W.add(tuple((b*i-a*j)/(b-a) for i,j in zip(x,y)))
        return W

    def extra_contact(D):
        assert len(D) in ((6,7,8) if n==7 else (k-1,k))
        if len(D)<k:
            assert all(j in adj[i] for i,j in combinations(D,2))
            if n==5:
                triangles={D}
                stack=[D]
                while stack:
                    T=stack.pop()
                    for action in reflections:
                        Y=frozenset(action[i] for i in T)
                        if Y not in triangles:
                            triangles.add(Y)
                            stack.append(Y)
                assert all(len(T&D)<=1 for T in triangles-{D})
            elif len(D)==k-1:
                assert all(len(adj[i]&D)<k-2 for i in U-D)
        else:
            assert all(pair[i][j]>=0 for i,j in combinations(D,2))
        V,unbounded=generators(n,[coeff[i] for i in D],[coeff[i] for i in U-D])
        assert not unbounded
        W=cut([(sq(x)-2,x) for x in V])
        for x in W:
            for y in W:
                q=ip(x,y)
                assert q>1 or (q==1 and (x in index or y in index))
        return len(W)

    def deep_set(v):
        return frozenset(i for i in U if dot(coeff[i],v)==1)
    def cross_set(v):
        return frozenset(i for i in U if dot(coeff[i],v)>1)
    assert sq(cross)==4 and all(t.is_Integer for t in H*s.Matrix(cross))
    assert len(cross_set(cross))==2*n-4
    triangle={6:(0,0,0,1,0,0),7:(0,0,1,0,0,0,0)}.get(n)
    if triangle:
        assert sq(triangle)==6 and dot(coeff[theta],triangle)==3
        assert sum(dot(c,triangle)==3 for c in coeff)==2

    # Restrict x to the dominant part of P. At a root outside D the
    # inequality 2<x,r> <= |x|^2 is necessary. A single cut suffices.
    corners=[tuple(0 if i!=j else 1/s.Rational(coeff[theta][i]) for j in range(n))
             for i in range(n)] + [(0,)*n]
    radius={v:[] for v in deep}
    def deep_bound(D,frontier):
        for v in deep:
            if not deep_set(v)<=spread(D):continue
            for i in sorted(frontier):
                W=cut([(sq(x)-2*dot(coeff[i],x),x) for x in corners])
                rho=max(sq(x)-ip(x,v)+sq(v)/4 for x in W)
                if 2*rho<1 and all(sq(x)<2*ip(x,v) for x in W if sq(x)):
                    radius[v].append(rho)
                    return
        raise AssertionError(('unclassified',D))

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
                bad=[x for x in V if sq(x)>=2 and x not in index]
                if bad:
                    if all(sq(x)==2 for x in bad):
                        bad=[x for x in bad if cross_set(x)==D]
                        if not bad:
                            records['inexact violation set']+=1
                    if bad:
                        if n==7 and len(D)==6:
                            assert all(sq(x)==2 and all(dot(coeff[i],x)==s.Rational(3,2)
                                                          for i in D) for x in bad)
                        records[(len(D),extra_contact(D))]+=1
            else:
                bad=[x for x in V if sq(x)>0 and sq(x)>=2*dot(coeff[theta],x)]
                if bad or unbounded:
                    if not unbounded and len(bad)==1 and bad[0] in (cross,triangle):
                        assert sq(bad[0])==2*dot(coeff[theta],bad[0])
                        records['cross bound' if bad[0]==cross else 'triangle']+=1
                    else:
                        deep_bound(D,frontier)
                        records['deep']+=1
            for i in frontier:visit(D|{i})
        visit(frozenset())
        return len(seen),dict(records)
    print(n, 'reflection cases', cases, 'contact', chamber('contact'),
          'hole', chamber('hole'), flush=True)

    # Orbit maps must be injective so that a mark set identifies its direction.
    classes=[]
    for label,v in [('cross',cross),('triangle',triangle)]:
        if v is None:continue
        vectors=orbit(A,s.Matrix(v))
        table={cross_set(u):u for u in vectors}
        assert len(table)==len(vectors)
        classes.append((label,cross_set(v),table))
    for j,v in enumerate(deep):
        X=deep_set(v)
        vectors=orbit(A,s.Matrix(v))
        table={deep_set(u):u for u in vectors}
        assert len(table)==len(vectors)
        classes.append(('deep'+str(j),X,table))
        # Cluster about v. At every vertex the incident directions are exactly
        # the corresponding orientation of the same deep mark set.
        C={sub(v,u) for u in vectors}
        assert (n,sq(v),len(C)) in ((5,1,10),(5,s.Rational(5,4),16),
                                     (6,s.Rational(4,3),27),(7,s.Rational(3,2),56))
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
        print(n, 'deep', j, 'cluster', len(C), 'max midpoint radius squared',
              max(radius[v]), flush=True)

    for label,D,table in classes:
        print(n, label, 'orbit', len(table), end='')
        for other,E0,others in classes:
            compatible=0
            for E,u in others.items():
                if spread(D|E)==U:continue
                compatible+=1
                if 'triangle' in (label,other):
                    assert label==other and table[D]==u
                elif label=='cross' and other=='cross':
                    if ip(table[D],u)<=0:
                        assert n in (6,7) and all(a==-b for a,b in zip(table[D],u))
                elif label=='cross':
                    assert D<=E and ip(table[D],u)==2
                elif other=='cross':
                    assert E<=D and ip(table[D],u)==2
                else:
                    assert D==E and table[D]==u
            print(' with', other, compatible, end='')
        print(flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    e6=[(1,3),(3,4),(2,4),(4,5),(5,6)]
    check(5,[(1,2),(2,3),(3,4),(3,5)],40,12,4,(0,0,0,1,1),
          [(1,0,0,0,0),(0,0,0,1,0),(0,0,0,0,1)])
    check(6,e6,72,20,6,(1,0,0,0,0,1),[(1,0,0,0,0,0),(0,0,0,0,0,1)])
    check(7,e6+[(6,7)],126,32,8,(0,0,0,0,0,1,0),[(0,0,0,0,0,0,1)])
