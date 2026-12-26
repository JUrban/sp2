"""Arithmetic for the four-dimensional cell-volume and root-star corollaries."""
from fractions import Fraction as F
from itertools import product
from math import comb

if not __debug__:
    raise RuntimeError("Enable assertions")

def norm2(x):
    return sum(i*i for i in x)

def dot(x,y):
    return sum(i*j for i,j in zip(x,y))

def volume():
    a,b = [sum(F(2*comb(i+2,2),(-3)**i*(2*i+k)) for i in range(5))*48/F(314,100)**2
           for k in (3,5)]
    assert a-b < F(91,100) and b/3 < F(37,100)
    assert 6*91+4*37+3*19 <= 60*13
    assert 1-4/F(22,7)**2 < F(3,5)
    assert 48*F(2,5)/(15*F(314,100)**2) < F(3,5)
    print("Cropped cell error coefficient 3/5")
    print("Cubic deficit coefficient", F(181,1000)*F(30000,29999))

def star():
    X = [x for x in product(range(-1,2),repeat=4) if norm2(x)==2]
    assert len(X)==24
    rows = []
    for i,x in enumerate(X):
        rows.append([a if i==j else 0 for j in range(24) for a in x])
        adj = [y for y in X if dot(x,y)==1]
        assert len(adj)==8 and tuple(map(sum,zip(*adj)))==tuple(4*a for a in x)
        for j,y in enumerate(X[:i]):
            if y in adj:
                rows.append([a for k in range(24)
                             for a in (y if i==k else x if j==k else (0,0,0,0))])
    assert len(rows)==120
    pivots = {}
    for row in rows:
        a = list(map(F,row))
        for i in range(96):
            if a[i]==0:
                continue
            if i not in pivots:
                pivots[i] = [v/a[i] for v in a]
                break
            a = [u-a[i]*v for u,v in zip(a,pivots[i])]
    assert len(pivots)==90
    print("Root-star rank",len(pivots),"of 96")

if __name__=="__main__":
    volume()
    star()
