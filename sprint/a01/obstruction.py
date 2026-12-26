"""Exact seven-site counterexample to ordinary Voronoi area >= 1/2."""
from fractions import Fraction as F
from itertools import combinations

def dot(p, q):
    return p[0]*q[0] + p[1]*q[1]

def cross(p, q):
    return p[0]*q[1] - p[1]*q[0]

def sq(p):
    return dot(p, p)

def corner(p, q):
    # Solve 2 p.z = |p|^2 and 2 q.z = |q|^2.
    d = 2*cross(p, q)
    assert d > 0
    return ((sq(p)*q[1] - sq(q)*p[1])/d,
            (p[0]*sq(q) - q[0]*sq(p))/d)

def cycle(items):
    return zip(items, items[1:] + items[:1])

a, b = F(3, 7), F(-4, 7)
u, v = F(144, 145), F(17, 145)
ring = [(a,a), (-v,u), (b,a), (-u,-v), (b,b), (a,b)]
labels = [1, 2, 3, 2, 1, 3]
sites = list(zip(ring, labels)) + [((0,0),0)]
for (p,i), (q,j) in combinations(sites, 2):
    dist2 = sq((p[0]-q[0], p[1]-q[1]))
    assert dist2 >= [2, F(1,4), 1, F(1,4)][(i-j)%4]
verts = [corner(p,q) for p,q in cycle(ring)]
for z in verts:
    assert sum(2*dot(p,z) == sq(p) for p in ring) == 2
    assert all(2*dot(p,z) <= sq(p) for p in ring)
area = sum(cross(a,b) for a,b in cycle(verts))/2
assert area == F(60108259,120228360) < F(1,2)
print("Central Voronoi area", area)
