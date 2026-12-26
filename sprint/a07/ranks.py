"""Both first and second rank allocations are too small at a single site."""
from fractions import Fraction as F
from itertools import combinations

def dot(p,q):
    return p[0]*q[0]+p[1]*q[1]

def det(p,q):
    return p[0]*q[1]-p[1]*q[0]

def sq(p):
    return dot(p,p)

def sub(p,q):
    return p[0]-q[0],p[1]-q[1]

def polygon(vertices):
    def chain(vertices):
        out=[]
        for p in vertices:
            while len(out)>=2 and det(sub(out[-1],out[-2]),sub(p,out[-2]))<=0:
                out.pop()
            out.append(p)
        return out[:-1]
    vs=sorted(set(vertices))
    return chain(vs)+chain(vs[::-1])

def pairs(vs):
    return zip(vs,vs[1:]+vs[:1])

def area(normals):
    # Strictly interior origin in convex hull guarantees bounded intersection.
    hull=polygon(normals)
    assert len(hull)>=3 and all(det(a,b)>0 for a,b in pairs(hull))
    vertices=[]
    for a,b in combinations(normals,2):
        d=2*det(a,b)
        if d:
            z=((sq(a)*b[1]-sq(b)*a[1])/d,(sq(b)*a[0]-sq(a)*b[0])/d)
            if all(2*dot(p,z)<=sq(p) for p in normals):
                vertices.append(z)
    vs=polygon(vertices)
    assert len(vs)>=3
    return sum(det(a,b) for a,b in pairs(vs))/2

a,b,u,v = F(3,7),F(-4,7),F(144,145),F(17,145)
sites=[((a,a),1),((b,a),3),((b,b),1),((a,b),3),
       ((u,v),2),((-v,u),2),((-u,-v),2),((v,-u),2)]
for (p,i),(q,j) in combinations(sites+[((0,0),0)],2):
    assert sq(sub(p,q))>=[2,F(1,4),1,F(1,4)][(i-j)%4]
normal=[p for p,i in sites]
first=area(normal)
second=sum(area(normal[:i]+normal[i+1:])-first for i in range(len(sites)))
print('First rank',first,'second rank',second)
assert first<F(1,2) and second<F(1,2)
