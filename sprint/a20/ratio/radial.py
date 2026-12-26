"""Directed interval checks of radial inversion and Fourier estimates."""
from params import A, C, N, alpha, ball, c, d, lines, m, p, roots, total, secant, slope_bound

P = ball(p)
N0 = ball(N)
H = A(1)/2
d1 = ball(d)
cc = ball(c)
cut = A(".00001" if secant else ".0001")
beta_min = A(".000008" if secant else ".00004")
all_roots = roots + [(C(P),-alpha)]
norms = [(z,v,abs(H-z)) for z,v in all_roots]


def bisect(func, l, r, depth=0):
    assert depth < 42, (l,r)
    mid = (l+r)/2
    rad = (r-l)/2
    if func(mid,rad,A(mid,rad)):
        return 1
    return (bisect(func,l,mid,depth+1) +
            bisect(func,mid,r,depth+1))


def near(mid,rad,t):
    # t=r-p ranges from 0 to .0001. Combine the pole with log(x)/N.
    top = mid+rad
    inv = 1/N0
    bound = (-2*alpha+inv)*(top/(H-P)).log() + inv*((H-P)/(P+top)).log()
    for z,v,w in norms[:-1]:
        bound += 2*v*(abs(P+t-z)/w).log()
    return bound>0


def regular(mid,rad,t):
    J = Jp = A(0)
    for z,v,w in norms:
        J += 2*v*(abs(mid-z)/w).log()
        Jp += 2*v*(1/(t-z)).real
    return J>rad*abs(Jp)


def far(mid,rad,t):
    # t=1/r
    return sum(2*v*(1/(1-t*z)).real for z,v in all_roots)>0


def curvature(mid,rad,x):
    # Use x=(r-p)/r on the entire half-line.
    beta = x*x + 2*alpha
    W = 2*x*x*x + 4*alpha
    cubic = W
    fourth = 6*x*x*x*x + 12*alpha
    for z,v in roots:
        h = P*x/(P-z*(1-x))
        if not h.is_finite():
            return False
        beta -= 2*v*(h*h).real
        W += 4*abs(v)*abs(h)**3
        if secant:
            cubic -= 4*v*(h*h*h).real
            fourth += 12*abs(v)*abs(h)**4
    if not beta_min < beta < 2:
        return False
    bound = (2*W).upper()
    if secant:
        bound = min(bound,(abs(cubic)+A(".026")*fourth).upper())
    return bound<105*beta and bound<5000*beta*beta.sqrt()


def real_tests():
    s = A(".000005" if secant else ".00005")
    interval = A(H,s)
    assert sum(-2*v*(1/((interval-z)*(interval-z))).real
               for z,v in all_roots)>H
    if secant:
        assert slope_bound**2 < N0/100 and (cut/(cut+P)).log() > A("-10.9")
    else:
        assert slope_bound**2 < N0 and (cut/(cut+P)).log() > -9
    print("real regions", bisect(near,A(0),cut),
          bisect(regular,P+cut,H-s), bisect(regular,H+s,A(10)),
          bisect(far,A(0),A(".1")), flush=True)
    print("curvature cells", bisect(curvature,A(0),A(1)), flush=True)


def constants():
    X = N0.sqrt()
    T = 15000
    eps = A("5e-7")
    assert 18*T < X and (1-18*T/X)**3 > H
    assert 105*T/(6*X) < A(".2")
    assert T*beta_min.sqrt() > 10
    if secant:
        assert (T/X)/(1-18*T/X)**4 < A(".026")
    k = 5000/(6*X)
    assert 1000*k < 1 and (-H-k).exp()*k.cos() > A(".6")
    tails = [A(-30).exp()/3,
             4*A(2).sqrt()*(-eps*T*T/4).exp()/(eps*T),
             2*A(2).sqrt()*X*A(2)**(-eps*N0/2)/(eps*N0/2-1)]
    assert all(t<A(".001") for t in tails)
    assert (A("1.2")-sum(tails))/(2*A.pi()*A(2).sqrt())>A(".1")
    assert A(".1")*(2*A.pi()).sqrt()*A(-12 if secant else -11).exp()>A("1e-6")
    a = d1-1
    assert (1-a*a).rsqrt()*(1/(6*m*(1-a))).exp()<1000
    assert (2*A.pi()).sqrt()*(A(1)/(12*m)).exp()<3
    assert 3*6*(12+A(12)/(m-1))/(2*A.pi())<40


def fourier_tail():
    # 100 bands of width .04. Bound |y|>=4 by |y|^{-m}.
    margin = A(10)
    for j in range(100):
        a,b = A(j)/25,A(j+1)/25
        r = (1+6*cc/(d1*(1+b*b)))/2
        L = -(2*r).log()
        for z,v,w in norms:
            L += 2*v*(abs(r-z)/w).log()
        margin = min(margin,(A(".28").log()-d1*L+(1+a*a).log()/2).lower())
    assert margin>0 and A(1)/4<A(".28")
    assert 3*(8+A(8)/(m-1))/(2*A.pi())<40
    print("tail log margin",margin.str(12),flush=True)


def fourier_lines():
    poles = [(C(0),d1-1-2*d1*total), (C(-cc/d1),-d1)]
    for z,v in all_roots:
        pole = cc/(2*d1*(z-H))
        assert v>0 or pole.real<0
        poles.extend([(pole,d1*v),(pole.conjugate(),d1*v)])
    count=0
    for beta,B,_,_ in lines:
        assert beta>0 and ball(B)>-A(6).log()
        data = [((ball(beta)-z.real)**2,z.imag,t) for z,t in poles]
        def test(mid,rad,unused):
            # Midpoint plus maximum linear remainder and quadratic error.
            # Near a zero with positive coefficient freeze its upper bound.
            value = slope = error = A(0)
            for x,y,t in data:
                a = mid-y
                dist = x + max(A(0),(abs(a)-rad).lower())**2
                if t>0 and not dist>rad*rad:
                    value += t*(x+(abs(a)+rad)**2).log()/2
                    continue
                if not dist>0:
                    return False
                q=x+a*a
                value += t*q.log()/2
                slope += t*a/q
                error += abs(t)/dist
            return value + rad*abs(slope) + rad*rad*error/2 < ball(B)
        n = bisect(test,A(0),A(6))
        count += n
        print("Fourier beta",str(beta),n,flush=True)
    print("Fourier total",count)

if __name__=="__main__":
    constants()
    real_tests()
    fourier_tail()
    fourier_lines()
