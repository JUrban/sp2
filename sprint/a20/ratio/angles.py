"""Recheck vertical decay via complex interval derivatives and reciprocal tangents."""
from params import A, alpha, ball, p, roots, total

tiny = A("5e-7")
k = 1 - 2*total - tiny
g = 2*alpha - tiny
P = ball(p)
assert k > 0 and g > 0

def geometry(x, rad):
    # q(s) = |1+s L|^2. Compute L at center and enclose L, L' across x.
    result = []
    X = A(x, rad)
    for z,weight in roots:
        value = P/(P-z*(1-X))
        if not value.is_finite():
            return None
        L = value*value - 1
        Lprime = (-2*z/P)*(value*value)*value
        a1 = 2*Lprime.real
        b1 = 2*(L.conjugate()*Lprime).real
        center = P/(P-z*(1-x))
        L0 = center*center-1
        a = 2*L0.real
        b = L0.real*L0.real + L0.imag*L0.imag
        result.append((weight, a, b, a1, b1))
    return result


def proof(cell, rad, right, low, high):
    # Return 1 if proved, 0 to prioritize cutting in x, -1 to prioritize s.
    mid = (low+high)/2
    width = (high-low)/2
    s = A(mid, width)
    at_zero = (low==0)
    t = A(0) if at_zero else mid
    pole = (1-right*right)/(right*right)
    constant = k*((1-t).log()+t/(1-t))
    linear = -k/(1-t)
    quadratic = A(0)
    da = db = neg = A(0)
    for v,a,b,ap,bp in cell:
        u = 1+t*(a+t*b)
        if v<0:
            # log q >= log u + (q-u)/u - (q-u)^2/(u q).
            deriv = abs(ap + s*bp)
            if at_zero:
                temp = abs(a + s*b)
                delta = temp + rad*deriv
                qmin = 1-high*delta
                if not qmin>0:
                    return -1 if not high*temp<1 else 0
            else:
                temp = width*abs(a+(s+t)*b)
                delta = temp + high*rad*deriv
                qmin = u - delta
                if not qmin>0:
                    return -1 if not u>temp else 0
            neg -= v*delta*delta/(qmin*u)
        elif not u > A("1e-10"):
            u = A(1)/2**32
        assert u>0
        scale = v/u
        if not at_zero:
            constant += v*(u.log()-1)+scale
        linear += scale*a
        quadratic += scale*b
        da += scale*ap
        db += scale*bp

    err = rad*abs(da+s*db)
    if at_zero:
        # The pole contribution vanishes at zero. Divide its chord by s.
        first = linear - g*(1+pole*high).log()/high
        last = first + high*(quadratic + neg)
        if first+err < 0 and last+err < 0:
            return 1
        return -1 if first>0 or last>0 else 0

    # Chord upper bound for the convex pole term, and chord error for
    # a possibly concave quadratic. No numerical derivative in s.
    constant += neg + max(A(0), (-quadratic).upper())*width*width
    for endpoint in (low,high):
        y = constant + endpoint*(linear + endpoint*quadratic)
        y -= g*(1+endpoint*pole).log()
        if not y+endpoint*err<0:
            return -1 if y>0 else 0
    return 1


def certify(l=A(0), r=A(1), s=A(0), t=A(1), depth=0, cell=None):
    assert depth < 60, (l,r,s,t)
    x = (l+r)/2
    rad = (r-l)/2
    if cell is None:
        cell = geometry(x,rad)
    status = 0 if cell is None else proof(cell,rad,r,s,t)
    if status==1:
        return 1
    if cell and ((t-s)>48*(r-l) or (status<0 and (t-s)*12>r-l)):
        y = (s+t)/2
        return (certify(l,r,s,y,depth+1,cell) +
                certify(l,r,y,t,depth+1,cell))
    return certify(l,x,s,t,depth+1) + certify(x,r,s,t,depth+1)

if __name__ == "__main__":
    print("reciprocal tangent cells", certify())
