"""Reflected-pair obstruction at a rational offset."""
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
    return (c-a[1],c-a[0])

def central_area(points):
    # The central site is 0. Check the five consecutive bisector intersections.
    normals=[points[i] for i in [8,7,4,5,1]]
    assert [(x>0,y>0) for x,y in normals] == [
        (False,False),(True,False),(True,True),(False,True),(False,False)]
    corners=[]
    for a,b in zip(normals,normals[1:]+normals[:1]):
        d=det(a,b)
        assert d>0
        z=(F(norm2(a)*b[1]-norm2(b)*a[1],2*d),
           F(norm2(b)*a[0]-norm2(a)*b[0],2*d))
        assert all(2*dot(n,z)<=norm2(n) for n in points)
        corners.append(z)
    return sum(det(a,b) for a,b in zip(corners,corners[1:]+corners[:1]))/2

c=F(17,48)
h=F('0.736')
A=[(0,0),(0,1),(-F(63,65),-F(16,65)),(1,0),(1,1)]
labels=[0,1,1,1,0]
B=list(map(reflect,A))
assert list(map(reflect,B))==A
assert norm2(B[0])<h*h
for i,a in enumerate(A):
    for j,b in enumerate(B):
        if i!=j:
            assert norm2(sub(a,A[j]))>=1+(labels[i]==labels[j])
        d=norm2(sub(a,b))
        assert d>=F(1,4)
        if bool(i)!=bool(j):
            assert d>h*h
area=central_area(A[1:]+B)
print(area,float(area))
assert area==F(220691,441894)<F(1,2)
