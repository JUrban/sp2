"""Sharp endpoints for the E6 and E7 uniform local alternatives."""
from faces import Graph
from collections import Counter


def shift(x,y):return tuple(a+b for a,b in zip(x,y))


def check(n,indices,expected,size):
    s=Graph(n)
    zero=(0,)*n
    Z={s.R[i] for i in indices}
    Y=Z|{shift(z,r) for z in Z for r in s.R}
    B=Y-Z
    assert zero in B
    assert len(B)==size and len(Z)==len(indices)
    print('Simple coefficient rows in Z')
    for z in sorted(Z):print(z)
    degrees=Counter()
    for x in B:
        shell={shift(x,r) for r in s.R}
        a=len(shell&Z)
        b=len(shell&B)
        c=len(shell-Y)
        assert a>0 and c>0 and b<=expected[1]
        degrees[b]+=1
        if x==zero:
            assert (a,b,c)==expected
            print('Center counts inside, boundary, outside',a,b,c)
    print('Bad degree histogram',sorted(degrees.items()))


if __name__=='__main__':
    check(6,[0,1,22,34],(4,39,29),202)
    check(7,[0,1,25,33,39,53],(6,71,49),482)
