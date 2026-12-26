"""Independent packing check using the exact average caps from independent.py."""
from bisect import bisect_right
from fractions import Fraction
from math import comb
from hashlib import sha256
import json
import sys

from flint import fmpq as Q, fmpq_poly as Polynomial, fmpz_poly, arb, arb_poly, ctx
from independent import path_for, dimensions, CERTS, X, check, gegen, strictly_positive

ONE = Q(1)
HALF = Q(1,2)


def rational(text):
    x = Fraction(text)
    return Q(x.numerator,x.denominator)


def parse(w):
    n = w["n"]
    if "knots" not in w or "phi" not in w or "gegenbauer" not in w:
        tree = "compact_profiles_20261212" if n<=12 or n==16 else "two_shells_20261225"
        path = CERTS.parents[3]/"external/alexlegeartis_SpherePackings/research"/tree/f"certificates/d{n}.json"
        source = json.loads(path.read_text())
        assert source['dimension']==n
        w = {**source,**w}
    r,y,c,l,d = [list(map(Q,w[key])) for key in ('knots','phi','gegenbauer','between','long')]
    assert len(r)==len(y) and 0==r[0]<r[-1]<1 and y[0]==0
    assert len(d)==len(l)>=len(c)>1 and c[0]==1
    assert min(c)>=0 and min(d)>=0
    c.extend([Q(0)]*(len(l)-len(c)))
    assert all(a*z>=b*b for a,b,z in zip(c,l,d))
    r = [x+1 for x in r]
    assert all(a<b for a,b in zip(r,r[1:]))
    slopes = [(y[j+1]-y[j])/(r[j+1]-r[j]) for j in range(len(r)-1)]
    assert slopes==sorted(slopes) and slopes[0]>=0
    j = w['split']
    assert type(j) is int and 0<j<len(r)-1
    return (r,y,slopes,r[j]),(c,l,d)


def model(n,coeffs):
    return sum(a*gegen(n,j,X)/comb(n+j-3,j) for j,a in enumerate(coeffs))


def short_triangles(P,profile):
    """Check exp(phi(v))*A(t)+exp(phi(u))*A(alpha)+A(beta) on short cells."""
    R,Y,S,cut = profile
    small = range(R.index(cut))
    stack = [(i,j,R[i],R[i+1],R[j],R[j+1],0) for i in small for j in small if i<=j]
    cnt = 0

    def value(x):
        m = x.mid()
        q = P(arb_poly([m,1]))
        return q(x-m), q.derivative()(x-m)

    def e(i,x):
        return (Y[i]+S[i]*(x-R[i])).exp()

    def part(i,u,v):
        # Term exp(phi(u))*A((1+v-u)/(2 sqrt(v))) and both derivatives.
        root = v.sqrt()
        c = (1+v-u)/(2*root)
        F,D = value(c)
        E = e(i,u)
        return E*F, E*(S[i]*F-D/(2*root)), E*D*(u+v-1)/(4*v*root)

    while stack:
        i,j,a,b,l,h,depth = stack.pop()
        if a>h:
            continue
        b,l = min(b,h),max(l,a)
        um,vm,ur,vr = [arb(x/2) for x in (a+b,l+h,b-a,h-l)]
        u,v = arb(a).union(arb(b)),arb(l).union(arb(h))
        F,Fu,Fv = part(i,u,v)
        G,Gv,Gu = part(j,v,u)
        root = (u*v).sqrt()
        H,D = value((u+v-1)/(2*root))
        if F+G+H<0:
            cnt+=1
            continue
        du = abs(Fu+Gu+D*(1+u-v)/(4*u*root))*ur
        dv = abs(Fv+Gv+D*(1+v-u)/(4*v*root))*vr
        center = (e(i,um)*P((1+vm-um)/(2*vm.sqrt())) +
                  e(j,vm)*P((1+um-vm)/(2*um.sqrt())) +
                  P((um+vm-1)/(2*(um*vm).sqrt())))
        if center+du+dv<0:
            cnt+=1
            continue
        assert depth<100 and center<0
        if du.upper()>dv.upper():
            m=(a+b)/2
            stack.extend([(i,j,a,m,l,h,depth+1),(i,j,m,b,l,h,depth+1)])
        else:
            m=(l+h)/2
            stack.extend([(i,j,a,b,l,m,depth+1),(i,j,a,b,m,h,depth+1)])
    return cnt


def triangles(n,profile,blocks):
    R,Y,S,cut = profile
    def phi(v):
        assert 1<=v<=R[-1]
        j = min(len(S)-1,bisect_right(R,v)-1)
        return Y[j]+(v-R[j])*S[j]

    ctx.prec = 180
    A,B,D = [model(n,q) for q in blocks]
    strictly_positive(-A,-1,HALF)
    strictly_positive(-B,-1,HALF)
    strictly_positive(-D,-1,1-cut/(2*R[-1]))
    strictly_positive(A.derivative(),HALF,ONE)
    A,B,D = arb_poly(A),arb_poly(B),arb_poly(D)

    def cosine(u,v,t):
        return arb(u+v-t)/(2*arb(u*v).sqrt())

    def upper(P,x,y):
        c,h = (x+y)/2,(y-x)/2
        q = P(arb_poly([c,h])).coeffs()
        return q[0]+sum(map(abs,q[1:]))

    counts = []
    for case,(first,second,third) in enumerate(((A,A,A),(A,B,B),(B,B,D))):
        if case==0:
            counts.append(short_triangles(A,profile))
            continue
        top = R[-1]
        stack = [(ONE,top,ONE,top,0)]
        count = 0
        while stack:
            a,b,l,h,depth = stack.pop()
            if a>h:
                continue
            b,l = min(b,h),max(l,a)
            # Squared lengths are t,tu,tv. a<=u<=b and l<=v<=h.
            t = [ONE,max(ONE,cut/h),max(ONE,cut/b)][case]
            if t>cut or t*l>R[-1] or (case==1 and t*a>cut):
                continue
            if case==1:
                b = min(b,cut/t)
            assert a<=b and l<=h
            Ymax = upper(second,cosine(1,l,b),cosine(1,h,a))
            Zmax = upper(third,cosine(a,l,1),cosine(b,h,1))
            bracket = Ymax + arb(phi(t)-phi(t*a)).exp()*Zmax.max(0)
            if bracket<0:
                count+=1
                continue
            Xmax = upper(first,cosine(1,a,h),cosine(1,b,l))
            ratio = arb(phi(t*b)-phi(t*l)).exp() if b<l else arb(1)
            if Xmax+ratio*bracket.max(0)<0:
                count+=1
                continue
            assert depth<100 and count<500000, (case,count,depth,a,b,l,h)
            if b-a>h-l:
                m=(a+b)/2
                stack.extend([(a,m,l,h,depth+1),(m,b,l,h,depth+1)])
            else:
                m=(l+h)/2
                stack.extend([(a,b,l,m,depth+1),(a,b,m,h,depth+1)])
        counts.append(count)
    return counts


def laguerre(n,z):
    # Coefficient of x^i in normalized Laguerre_j equals (-1)^i binom(j,i)/(n/2)_i.
    p,h = [],[]
    factor = ONE
    for i in range(len(z)):
        p.append(factor*sum(z[j]*comb(j,i) for j in range(i,len(z))))
        h.append(factor*sum(z[j]*comb(j,i)*(-1)**j for j in range(i,len(z))))
        factor *= Q(-2,n+2*i)
    return Polynomial(p),Polynomial(h)


def ray(P,left):
    """Descartes test on left <= x < infinity by integral Möbius transforms."""
    stack = [(P(Polynomial([left,256])).numer(),0)]
    count = 0
    while stack:
        p,depth = stack.pop()
        c = p.coeffs()
        assert c[0]>0 and c[-1]>0 and depth<90
        if min(c)>=0:
            count+=1
            continue
        shift = fmpz_poly([1,2])
        stack.extend([(p(shift),depth+1),(fmpz_poly(c[::-1])(shift),depth+1)])
    return count


def pieces(w,profile,blocks,caps):
    R,Y,S,cut = profile
    c,l,d = blocks
    costs = list(map(Q,w['costs']))
    assert len(costs)==len(caps) and all(x>=0 for x in costs)
    assert all(1<t<R[-1] and m>0 and gamma>=0 for t,m,k,gamma in caps)
    edges = sorted(set(R+[t for t,m,k,gamma in caps]))
    for a,b in zip(edges,edges[1:]):
        j = bisect_right(R,a)-1
        slope = S[j]
        mid = (a+b)/2
        phi = Y[j]+slope*(mid-R[j])
        alpha,beta = (ONE,ONE) if b<=cut else (l[0],sum(d)/sum(c))
        paid = [(x/m,k,gamma) for (t,m,k,gamma),x in zip(caps,costs) if b<=t and x>0]
        yield a,b,alpha,beta,paid,slope,phi


def pair(P,s,C,amp,short,piece):
    """After scaling by exp(s*v/2), lower-bound allowance minus test function."""
    a,b,alpha,beta,paid,slope,phi = piece
    stack = [(a,b,0)]
    cnt = 0
    order = 20
    while stack:
        lo,hi,depth = stack.pop()
        m,r = (lo+hi)/2,(hi-lo)/2
        g = amp*(-arb(phi+slope*(m-(a+b)/2))).exp()
        base = arb(s*m/2).exp()
        factors = [(2*base*C*alpha*g/short,s/2-slope),
                   (-base*C*beta*g*g/short,s/2-2*slope)]
        A = [arb(0)]*order
        # Positive scaled charges v^(-k)*exp(s*v/2) are convex for k>=0.
        for weight,k,gamma in paid:
            q = base*weight*(1+gamma)*arb(m)**(-k)
            A[0] += q
            A[1] += q*r*(s/2-k/m)
            if gamma:
                # The negative term uses the upper secant of a convex function.
                jl,jh=[weight*gamma*arb(v)**(-2*k)*arb(s*v/2).exp() for v in (lo,hi)]
                A[0] -= (jh+jl)/2
                A[1] -= (jh-jl)/2
        remainder = arb(0)
        for coeff,rate in factors:
            d = arb(rate*r)
            for i in range(order):
                A[i] += coeff
                coeff = coeff*d/(i+1)
            remainder += abs(coeff)*abs(d).exp()
        tail = arb_poly(A)-P(arb_poly([arb(s*m),arb(s*r)]))
        if tail[0] > remainder+sum(map(abs,tail.coeffs()[1:])):
            cnt += 1
        else:
            assert depth < 80,(lo,hi,tail[0])
            stack.extend([(lo,m,depth+1),(m,hi,depth+1)])
    return cnt


def packing(n):
    raw = path_for(n).read_bytes()
    print(n,"witness",sha256(raw).hexdigest(),flush=True)
    w = json.loads(raw)
    assert type(w['n']) is int and w['n']==n
    caps = check(n,w)
    assert not w['prior_counts']
    profile,blocks = parse(w)
    cells = triangles(n,profile,blocks)
    print(n,'angular PASS',cells,flush=True)
    s,C,amp = (Q(w[k]) for k in ('s0','C','amplitude'))
    assert min(s,C,amp)>0
    z = list(map(Q,w['laguerre']))
    P,H = laguerre(n,z)
    assert P(0)>0 and H(0)>0
    rays = ray(H,0),ray(-P,s*profile[0][-1])
    print(n,'rays PASS',rays,flush=True)
    ctx.prec = 500
    p = arb_poly(P)
    cnt = sum(pair(p,s,C,amp,sum(blocks[0]),piece)
              for piece in pieces(w,profile,blocks,caps))
    total = P(0)+C+sum(map(Q,w['costs']))
    a = arb(n)/2
    density = (arb(s)/8)**a * total / (a+1).gamma() / H(0)
    old = json.loads((CERTS.parents[1]/f'certificates/d{n}.json').read_text())
    assert 0<density<arb(rational(w['upper']))<arb(rational(old['upper']))
    print(n,'radial PASS',cnt,'pieces',density.str(20),'<',w['upper'],flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dims = dimensions(sys.argv[1:])
    assert dims
    for n in dims:
        packing(n)
    print("PASS independent packing checks",dims)
