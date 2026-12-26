"""E7 restricted six-omission geometry by exact chamber intersections."""
from fractions import Fraction as F
from itertools import combinations
import sympy as sy
from faces import Graph, dot, mul


def verify(s):
    def forbidden(T):
        return len(T)>6 or (len(T)==6 and len(set.union(*(s.C[i] for i in T)))>77)
    def spread(T,rounds):
        for _ in range(rounds):
            T=T|{i for i in s.I-T if forbidden({i}|(s.A[i]&T))}
        return T==s.I
    assert spread(s.C[0],3)
    pos={i for i,r in enumerate(s.R) if min(r)>=0}
    assert len(pos)==63
    above={i:{j for j in pos-{i} if all(a<=b for a,b in zip(s.R[i],s.R[j]))} for i in pos}
    theta,=[i for i in pos if not above[i]]
    highest=tuple(F(x) for x in sy.Matrix(s.dual).inv()*sy.Matrix(s.R[theta]))
    def vertices(roots):
        assert all(any(r[i] for r in roots) for i in range(7))
        yield (F(0),)*7
        for k in range(1,min(7,len(roots))+1):
            for J in combinations(range(7),k):
                for H in combinations(roots,k):
                    A=sy.Matrix([[r[j] for j in J] for r in H])
                    if not A.det():continue
                    point=[F(0)]*7
                    for j,t in zip(J,A.inv()*sy.ones(k,1)):point[j]=F(t)
                    if min(point)>=0 and all(dot(r,point)<=1 for r in roots):yield tuple(point)
    seen=set()
    a=[]
    b=[]
    def visit(D):
        if D in seen:return
        seen.add(D)
        contact=not forbidden(D)
        hole=not spread(D,4)
        if not (contact or hole):return
        front={i for i in pos-D if above[i]<=D}
        for v in vertices([s.R[i] for i in front]):
            sq=dot(v,mul(s.dual,v))
            if contact and v!=highest:a.append(sq)
            if hole and sq:b.append(sq/(2*dot(v,s.R[theta])))
        for i in front:visit(D|{i})
    visit(frozenset())
    assert max(a)<=F(15,8) and max(b)<=F(7,8)
    print('Dominant sets visited',len(seen),'contact and hole maxima',max(a),max(b))
    pairs={frozenset({i,s.R.index(tuple(a-b for a,b in zip(s.R[0],s.R[i])))}) for i in s.A[0]}
    assert len(pairs)==16
    for lost in combinations(pairs,3):
        live=pairs-set(lost)
        D={0}|set.union(*(set(T) for T in live))
        gen=[s.ref[i] for i in D]
        queue=list(D)
        for i in queue:
            for g in gen:
                if g[i] not in D:
                    D.add(g[i])
                    queue.append(g[i])
        assert D==s.I
    print('Reflection spanning after loss of any three pairs passed')


if __name__=='__main__':verify(Graph(7))
