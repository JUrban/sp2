"""Independent cyclic check in 51D with first derivatives and no stored trace."""
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement
from flint import fmpq as Q, fmpq_poly as P, arb, arb_poly as A, ctx
from caps import gegenbauer
from density import POWER, loaded, positive_unit
import json


def angular(source):
    assert source['dimension']==51 and source['R']=='19/13' and source['powers']==[6,10,14]
    basis = [Q(c)*p/p(1) for c,p in zip(source['co'],gegenbauer(51,29))]
    assert len(basis)==len(source['B'])==30
    ix = list(combinations_with_replacement(range(3),2))
    pol = {}
    for i,j in ix:
        assert all(B[i][j]==B[j][i] for B in source['B'])
        pol[i,j] = pol[j,i] = sum((Q(B[i][j])*p for p,B in zip(basis,source['B'])),P([]))
    # Bernstein controls of the bidegree-(2,2) polynomial in the fourth powers.
    for i,j in ix:
        v = P([])
        for a,s in enumerate([1,Q(i,2),i==2]):
            for b,t in enumerate([1,Q(j,2),j==2]):
                if s and t:
                    v += pol[a,b]*(s*t)
        positive_unit(-A(v)(A([-1,arb(3)/2])))
    terms = [A(pol[i,j]) for i,j in ix]

    @lru_cache(maxsize=1024)
    def expand(i):
        center = arb(i)/1024
        poly = [p(A([center,1])) for p in terms]
        return center,poly,[p.derivative() for p in poly]

    def get(x,grad):
        c,f,g = expand(round(float(x.mid())*1024))
        z = x-c
        return [p(z) for p in f],[p(z) for p in g] if grad else None
    return get


def bilinear(p,u,v):
    a,b,c,d,e,f = p
    return a+(u+v)*b+(u*u+v*v)*c+u*v*(d+(u+v)*e+u*v*f)


def cyclic(get,x,y,z,grad):
    U,V,W = x,x*y,x*y*z
    A,B,C = 19-6*U,19-6*V,19-6*W
    def term(a,b,r,s,t):
        mult = 1/(2*(r*s).sqrt())
        q = (r+s-t)*mult
        p,g = get(q,grad)
        u,v = (a*a)**2,(b*b)**2
        value = bilinear(p,u,v)
        if not grad:
            return value
        _,p1,p2,p3,p4,p5 = p
        d1 = p1+2*u*p2+v*(p3+(2*u+v)*p4+2*u*v*p5)
        d2 = p1+2*v*p2+u*(p3+(2*v+u)*p4+2*u*v*p5)
        w = 3*mult*bilinear(g,u,v)
        return value, 4*a*a*a*d1-w*(r-s+t)/r, 4*b*b*b*d2-w*(s-r+t)/s, 2*w

    first = term(U,V,A,B,C)
    second = term(U,W,A,C,B)
    third = term(V,W,B,C,A)
    z5 = (z*z)**2*z
    y5z5 = (y*y)**2*y*z5
    k,j = z*z5,y*z*y5z5
    if not grad:
        return first+k*second+j*third
    a,au,av,aw = first
    b,bu,bw,bv = second
    c,cv,cw,cu = third
    u,v,w = au+k*bu+j*cu,av+k*bv+j*cv,aw+k*bw+j*cw
    return a+k*b+j*c,(u+y*(v+z*w),x*(v+z*w)+6*z*y5z5*c,x*y*w+6*(z5*b+y*y5z5*c))


def verify(source):
    ctx.prec = 176
    get = angular(source)
    leaves = 0
    depth = 0
    def visit(center,radii,d):
        nonlocal leaves,depth
        depth = max(depth,d)
        args = [arb(m,r) for m,r in zip(center,radii)]
        val,der = cyclic(get,*args,True)
        if val<0:
            leaves+=1
            return
        factors = [abs(diff)*rad for diff,rad in zip(der,radii)]
        mid = cyclic(get,*center,False)
        if mid+sum(factors)<0:
            leaves+=1
            return
        assert d<120
        axis = max(range(3),key=lambda j:float(factors[j].abs_upper()))
        new = radii[:]
        new[axis] /= 2
        a,b = center[:],center[:]
        a[axis] -= new[axis]
        b[axis] += new[axis]
        visit(a,new,d+1)
        visit(b,new,d+1)
    visit([arb(1)/2]*3,[arb(1)/2]*3,0)
    return leaves,depth


if __name__=="__main__":
    source = loaded(POWER)
    key = sha256(json.dumps(source,sort_keys=True).encode()).hexdigest()
    count,depth = verify(source)
    print(f"51D power-profile PASS leaves={count} depth={depth} {key}")
