"""Sharp endpoints for the E7 uniform local alternative."""
from faces import Graph
from collections import Counter


def shift(x,y):return tuple(a+b for a,b in zip(x,y))


def main():
    s=Graph(7)
    zero=(0,)*7
    Z={s.R[i] for i in [0,1,25,33,39,53]}
    Y=Z|{shift(z,r) for z in Z for r in s.R}
    B=Y-Z
    assert zero in B
    assert len(B)==482 and len(Z)==6
    print('Simple coefficient rows in Z')
    for z in sorted(Z):print(z)
    degrees=Counter()
    for x in B:
        shell={shift(x,r) for r in s.R}
        a=len(shell&Z)
        b=len(shell&B)
        c=len(shell-Y)
        assert a>0 and c>0 and b<=71
        degrees[b]+=1
        if x==zero:
            assert (a,b,c)==(6,71,49)
            print('Center counts inside, boundary, outside',a,b,c)
    print('Bad degree histogram',sorted(degrees.items()))


if __name__=='__main__':main()
