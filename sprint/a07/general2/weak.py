"""Exact obstruction to redistributing ordinary areas within short components."""
from fractions import Fraction as F

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def norm2(a):
    return dot(a,a)
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def reflect(a):
    return tuple(v+(1-8*dot(a,q))*w for v,w in zip(a,q))
def central_area(points):
    # The central site is 0. Every other site n cuts at 2 n.x = |n|^2.
    # Check all consecutive intersections in a specified cyclic order.
    ids=[8,7,4,5,1]
    assert [(int(points[i][0]>0),int(points[i][1]>0)-int(points[i][1]<0)) for i in ids] == [(0,-1),(1,-1),(1,1),(0,1),(0,0)]
    normals=[points[i] for i in ids]
    corners=[]
    for a,b in zip(normals,normals[1:]+normals[:1]):
        d=det(a,b)
        assert d>0
        z=(F(norm2(a)*b[1]-norm2(b)*a[1],2*d),
           F(norm2(b)*a[0]-norm2(a)*b[0],2*d))
        assert all(2*dot(n,z)<=norm2(n) for n in points)
        corners.append(z)
    return sum(det(a,b) for a,b in zip(corners,corners[1:]+corners[:1]))/2
for t,h in [(F(5,13), F(71,100)), (F(41,99), F(736,1000))]:
    q=((1-t*t)/(2*(1+t*t)), t/(1+t*t))
    assert norm2(q)==F(1,4)
    A=[(0,0),(0,1),(-1,0),(1,0),(1,1)]
    B=list(map(reflect,A))
    assert B[0]==q
    assert list(map(reflect,B))==A
    for i,a in enumerate(A):
        for j,b in enumerate(B):
            if i or j:
                d=norm2(sub(a,b))
                assert d>=F(1,4)
                if i*j==0:
                    assert d>h*h
    area=central_area(A[1:]+B)
    print(area,float(area))
    assert area<F(1,2)
