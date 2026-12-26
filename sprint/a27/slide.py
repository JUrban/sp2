"""Uniform finite-dimensional constants for slide.md. Requires python-flint."""
from window import q, ctx, constants, excess

if not __debug__:
    raise RuntimeError("Enable assertions")

ctx.prec = 160
n0 = q(10)**6
w = 1/n0
lo,hi = q('.05955'),q('.07801')
length = q('.00045')
shift = q('.000009')
delta = q('.035')
d = q('1.14')
mu_min = q('.000394')
mu_max = q('.00068')
smax = q('.253')


imbalance = 4*(q('.000225')/q('.04'))**2


def relative(gap):
    return 1/(1-2*w/gap)/(1-2*w/q('.04'))**4/(1-6*w/q('.95'))**7/(1-imbalance)**2-1


def fixed():
    # Dimension and angle ranges, normalization.
    assert q('.078')+shift<hi
    assert 1/((1-2*w)*(1-4*w))<1+8*w
    assert constants(hi)[1]<smax
    assert constants(q('.06125')+w)[1]<q('.25')
    assert constants(lo)[0]>mu_min
    assert constants(lo)[1]*q('.99994')>q('.448')**2
    assert constants(q('.055'))[1]/((1-2*w)*(1-4*w)) < q('.435')**2
    assert (1+q('.055')/q('.005')**2)*(q('1.44')/q('1.448'))**2000<1
    assert 4*(1000*w)*(1+1000*w)/((1-2*w)*(1-4*w))<q('.064')**2
    assert (1+1000*w/q('.13')**2)*(q('1.2')/q('1.448'))**2<1
    assert (1+3*w)*(1+hi)/lo<20
    assert 6*2/(q('.448')*q('.04')*q('.2'))<3500
    assert constants(hi)[0]<mu_max
    assert 2*(mu_max*q('.225')+w)<q('.005')
    assert q('.05')-6*mu_max>q('.045')
    # Length, mean, and tail.
    pow23 = n0**(q(2)/3)
    assert 4/(1+2*lo)**3<3 and 4/(1+2*hi)**3>6*smax
    assert q('.254')*q.pi()**2/q('4.5')**2<q('.124')
    assert q.pi()**2/450**2<q('.00006')
    assert (1-q('.0014')/q('.2'))*q('2.4')>q('2.35')
    assert q('.08')*q('2.35')-q('.124')>q('.055')
    u = (20*n0.log()/n0).sqrt()
    assert 4*shift+16*w<q('.01')*u
    assert u<q('.017')
    assert 20*q('.49')/(16*q('.270'))>2
    assert pow23/n0**2<q('.01')
    assert 2/((2-smax)*(2-smax-q('.017')))<q('.67')
    assert 3*(length+shift)+q('.00006')*smax<q('.0014')
    # Perturbed weight bounds.
    assert q('.045')-q('3.6')*mu_max-4*w>q('.04')
    r = q('3.6')*mu_max
    assert 2*(2*hi+r)*(1+2*hi+r)/(1-2*r)**2<1
    assert 2*w<q('.01')*mu_min
    assert (mu_min*n0-8)/8>48
    assert 3*q('.975')**49<1
    assert (2*lo-q('.045'))*9/lo**2<190
    print("PASS angle, moment, perturbation and correction constants")


def scalar(g):
    mu,s = constants(g)
    # Bound (Bb)_p/b_p near the top using just the left ratio.
    z = 2*g-3*mu-2*w
    down = ((z-w)/(1+4*g))**2
    left = down*(1+2*g+z-2*w)*(1-2*w)/((2+4*g)*(3*mu+4*w))
    if not (left*(1-imbalance)>q('.0014')+2*s+excess(g,q(5))):
        return False
    w7 = s+excess(g,q(7))-delta
    prod = q(1)
    for i in range(1,9):
        prod *= s+excess(g,7+q(i)/2)-delta
    return (1+2/w7)**4<d**4*prod


def local(g,u):
    mu,s = constants(g)
    z = g*(2-g*u/9)
    if z<q('.045'):
        return 'outside'
    if not z>0:
        return None
    d1,d2,d3 = 1+mu*u,1+2*g+z,2+2*g+z
    x = excess(g,u)
    val = s+x
    ratio = d3*mu*u/(d1*d2)
    a = z/(1+2*z)
    wm = a*a/ratio
    wp = (1-a)**2*ratio
    lam = 1/u+mu*(4/(1+2*z)+1/d3+1/d2+1/d1)
    lm,lp = lam+2*mu/z,lam+2*mu/(1+z)
    half = q('.5')
    if not (lm*half<1 and lp*half<1):
        return None
    terr = relative((u-half)*mu)*(1+wm/(1-lm*half)+wp/(1-lp*half))
    r = half*mu
    variation = x*(1+r/z)**2*(1+r/(1+z))**2/(
        (1-half/u)*(1-r/d1)*(1+r/d2)*(1+r/d3))-x
    minimum = x-terr-q('.0014')
    if not (minimum>0 and terr+4*w/mu*(variation+terr)*(val+terr)/minimum<delta):
        return None
    if u<q(5) or z<q('.05'):
        return 'correction'
    large = q('3.6')
    if not (lm*large<1 and lp*large<1):
        return None
    total = wm/(1-large*lm)+wp/(1-large*lp)+1
    err = relative((u-large)*mu)*total
    deriv = err/q('.39')
    if not (total<20 and x-err>q('.0014')):
        return None

    def bounds(b):
        r = b*mu
        qx = x*(1+r/z)**2*(1+r/(1+z))**2/(
            (1-b/u)*(1-r/d1)*(1+r/d2)*(1+r/d3))
        bm,bp = wm/(1-b*lm),wp/(1-b*lp)
        weight = bm+bp+err
        change = bm*lm/(1-b*lm)+bp*lp/(1-b*lp)+deriv
        slope = qx*(1/(u-b)+mu*(2/(z+r)+2/(1+z+r)
                                      +1/(d1-r)-1/(d2+r)-1/(d3+r)))+deriv
        return qx,weight,slope,change

    def sign():
        a = q('1.6')
        init = q('.004')
        for i in range(1,9):
            b = 2*a*(9-i)/8
            radius = init+q('.039')*i
            qx,t,v,y = bounds(b)
            if i==1 and not 2*w*bounds(q('3.21'))[2] < init*mu*(2*x-qx-err-q('.0014')):
                return False
            h = 2-s-qx-err-t*radius
            if not (h>0 and (1+radius)*t<a*h
                    and (1+radius)*(v+y*radius)<q('.156')*h):
                return False
        return True

    def small(a):
        if not bounds(2*a)[0]+q('.0014')+err<3*(x-err-q('.0014')):
            return False
        prod = q(1)
        for i in range(1,9):
            qx,t,_,_ = bounds(2*a*i/8)
            prod *= (abs(2-val)+qx-x+err).max(t/a)
        threshold = q('.975')*d**8
        if prod<threshold:
            return True
        gamma4 = q(1)
        for i in range(1,13):
            gamma4 *= s+excess(g,u+q(i)/2)-delta
        return prod<threshold*gamma4**2

    if u>q(13) and sign():
        return 'positive'
    if u<q(18):
        for a in (q(1),q('1.3')):
            if small(a):
                return 'norm'
    return None


def verify():
    counts = dict(scalar=0,positive=0,norm=0,correction=0,outside=0)
    def one(a,b,depth=0):
        if scalar(a.union(b)):
            counts['scalar'] += 1
            return
        assert depth<20, (a,b)
        mid = (a+b)/2
        one(a,mid,depth+1)
        one(mid,b,depth+1)
    def two(a,b,c,e,depth=0):
        result = local(a.union(b),c.union(e))
        if result is not None:
            counts[result] += 1
            return
        assert depth<40, (a,b,c,e)
        if (b-a)*600>e-c:
            mid = (a+b)/2
            two(a,mid,c,e,depth+1)
            two(mid,b,c,e,depth+1)
        else:
            mid = (c+e)/2
            two(a,b,c,mid,depth+1)
            two(a,b,mid,e,depth+1)
    fixed()
    one(lo,hi)
    two(lo,hi,q(3),q(5))
    two(lo,hi,q(5),q(190))
    print("PASS boxes",counts,flush=True)
    bands()



def bands():
    for N,rate in [(10**6,'.000054'),(2*10**6,'.000076'),(5*10**6,'.000091'),(10**7,'.000098')]:
        count = [0]
        pow23 = q(N)**(q(2)/3)
        def gain(g,h,depth=0):
            x = g.union(h)
            mu = (x-length)**2/9
            s = constants(x)[1]
            j = s/(2-s)+q('.67')*(20*q(N).log()/N).sqrt()
            y = x+(-length).union(shift)
            v = q(0).union(w)
            t = (1-2*v)*(1-4*v)
            u = y*(1+y-3*v)
            deriv = (1+2*y-3*v)*t/(2*u.sqrt()*(4*u+t)**(q(3)/2))
            cost = (mu-q(8)/N)*(j*(s-q('.0014')).log()+((2-s)/d).log())
            cost -= (q('.08')/pow23+q(1)/N)*q(20).log()+(3500*pow23).log()/N
            if cost>q(rate) and j<q('.225') and 4*s.sqrt()*deriv>q('2.4'):
                count[0] += 1
                return
            assert depth<24,(N,g,h,cost,deriv)
            mid = (g+h)/2
            gain(g,mid,depth+1)
            gain(mid,h,depth+1)
        gain(q('.060'),q('.078'))
        print("PASS from",N,"saving",rate,"boxes",count[0])


if __name__=='__main__':
    verify()
