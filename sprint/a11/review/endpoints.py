"""Sharp endpoints for the D5, E6 and E7 good-neighbor alternatives."""
from faces import Graph
from collections import Counter
from itertools import product
from contacts import R as D5


def shift(x,y):return tuple(a+b for a,b in zip(x,y))


def five():
    Z={x for x in product((0,-1,1),repeat=5) if x.count(0)==4}
    Z.add((3,3,1,0,0))
    p=(1,1,1,0,0)
    check(D5,Z,p,(3,19,18),200)
    # Distinct vacant crosses have no adjacent vertices. In the
    # dominant chamber only one center difference can have norm^2 <= 8.
    small=[]
    for v in product(range(3),repeat=5):
        d=sum(x*x for x in v)
        if not (0<d<=8 and d%2==0 and sorted(v,reverse=True)==list(v)):continue
        if d>=max(4*v[0],2+2*(v[0]+v[1])):small.append(v)
    assert small==[(2,1,1,1,1)]
    print('Short differences of distinct cross centers',small)


def check(R,Z,p,expected,size):
    Y=Z|{shift(z,r) for z in Z for r in R}
    B=Y-Z
    assert p in B
    assert len(B)==size
    print('Cartesian rows in Z' if len(p)==5 else 'Simple coefficient rows in Z')
    for z in sorted(Z):print(z)
    degrees=Counter()
    for x in B:
        shell={shift(x,r) for r in R}
        a=len(shell&Z)
        b=len(shell&B)
        c=len(shell-Y)
        assert a>0 and c>0 and b<=expected[1]
        degrees[b]+=1
        if x==p:
            assert (a,b,c)==expected
            print('Center counts inside, boundary, outside',a,b,c)
    print('Bad degree histogram',sorted(degrees.items()))


def exceptional(n,indices,expected,size):
    s=Graph(n)
    check(s.R,{s.R[i] for i in indices},(0,)*n,expected,size)


if __name__=='__main__':
    five()
    exceptional(6,[0,1,22,34],(4,39,29),202)
    exceptional(7,[0,1,25,33,39,53],(6,71,49),482)
