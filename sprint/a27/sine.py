"""Uniform finite-dimensional constants for sine.md. Requires python-flint."""
from window import q, ctx, constants, excess, d

if not __debug__:
    raise RuntimeError("Enable assertions")

ctx.prec = 160
n0 = q(10)**7
w = 1/n0
lo,hi = q('.05999'),q('.07803')
alpha = q('.000029')
delta = q('.006')
mu_min = q('.000399')
mu_max = q('.00068')
smax = q('.253')


imbalance = 4*(q('.000015')/q('.04'))**2


def relative(gap):
    return 1/(1-2*w/gap)/(1-2*w/q('.04'))**4/(1-6*w/q('.95'))**7/(1-imbalance)**2-1


def fixed():
    # Dimension and angle ranges, normalization.
    assert q('.078')+alpha+w<hi
    assert 1/((1-2*w)*(1-4*w))<1+8*w
    assert constants(hi)[1]*(1+q('1e-7'))<smax
    assert constants(q('.06125')+w)[1]*(1+q('1e-7'))<q('.25')
    assert constants(lo)[1]>q('.45')**2
    assert constants(q('.055'))[1]/((1-2*w)*(1-4*w)) < q('.435')**2
    assert (1+q('.055')/q('.005')**2)*(q('1.44')/q('1.45'))**2000<1
    assert 4*(1000*w)*(1+1000*w)/((1-2*w)*(1-4*w))<q('.021')**2
    assert (1+1000*w/q('.17')**2)*(q('1.2')/q('1.45'))**2<1
    assert (1+3*w)*(1+hi)/(lo-w)<20
    assert 6*2/(q('.45')*q('.1')*q('.2'))<1500
    assert constants(hi)[0]<mu_max
    assert 2*(mu_max*q('.225')+w)<q('.005')
    assert q('.05')-6*mu_max>q('.045')
    # Length, mean, and tail.
    pow23 = n0**(q(2)/3)
    assert q('1.30')/pow23+w<alpha
    assert 4/(1+2*hi)**3>6*smax
    assert (smax.sqrt()+q('1.26')*alpha/(2*q('.45')))**2<q('.254')
    assert q('1.30')*q('1.26')-q('.254')*q.pi()**2/q('1.30')**2>q('.14')
    u = (20*n0.log()/n0).sqrt()
    assert 4*alpha+16*w<q('.03')*u
    assert u<q('.006')
    assert 20*q('.47')/(16*q('.264'))>2
    assert pow23/n0**2<q('.01')
    assert 2/((2-smax)*(2-smax-q('.006')))<q('.67')
    assert 4*alpha<q('.00012')
    # Perturbed weight bounds.
    assert q('.045')-q('3.6')*mu_max>q('.04')
    assert relative(q('2.5')*mu_min)<q('.00024')
    r = q('3.6')*mu_max
    assert 2*(2*hi+r)*(1+2*hi+r)/(1-2*r)**2<1
    # Interior comparison for D.
    rho = mu_max/2
    assert q('.045')**2/((1+2*hi)**2*(2*hi-q('.045'))*(1+2*hi)*(1+4*hi)*(2+4*hi))>q('.003')
    assert smax+q(36)/6<7
    assert q(1)/3+mu_max*(4+1+1+1+2/q('.045'))<q('.38')
    assert 7/(1-q('.38')/2)+1<10
    assert (1+rho/q('.045'))**2*(1+rho)**2/((1-q(1)/6)*(1-rho))<q('1.25')
    a = q('.00024')*((1+smax/q('.81'))/q('.003')+1/q('.81'))
    assert a<q('.11') and q('.00024')*(1+7/q('.81'))<q('.0024')
    assert 4*w/mu_min*(q('.25')+a)/(1-a)<q('.00041')
    assert (7+q('.0024'))*q('.00041')+q('.0024')<delta
    assert 2*w<q('.01')*mu_min
    assert constants(lo)[0]>mu_min
    assert (mu_min*n0-8)/8>497
    assert 3*q('.997')**498<1
    assert 9*(2*lo-q('.05'))/lo**2<176
    assert 2*hi-176*hi**2/9>q('.036')
    print("PASS angle, moment, perturbation and correction constants")


def scalar(g):
    mu,s = constants(g)
    # Bound (Bb)_p/b_p near the top using just the left ratio.
    z = 2*g-3*mu-2*w
    down = ((z-w)/(1+4*g))**2
    left = down*(1+2*g+z-2*w)*(1-2*w)/((2+4*g)*(3*mu+4*w))
    if not (left*(1-imbalance)>2*s+excess(g,q(5))):
        return False
    w7 = s+excess(g,q(7))-delta
    prod = q(1)
    for i in range(1,9):
        prod *= s+excess(g,7+q(i)/2)-delta
    return (1+2/w7)**4<d**4*prod


def local(g,u):
    mu,s = constants(g)
    z = g*(2-g*u/9)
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
    large = q('3.6')
    if not (lm*large<1 and lp*large<1):
        return None
    total = wm/(1-large*lm)+wp/(1-large*lp)+1
    err = relative((u-large)*mu)*total
    deriv = err/q('.39')
    if not (total<20 and x-err>q('.001')):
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
        init = q('.0005')
        for i in range(1,9):
            b = 2*a*(9-i)/8
            radius = init+q('.039')*i
            qx,t,v,y = bounds(b)
            if i==1 and not 2*w*bounds(q('3.21'))[2] < init*mu*(2*x-qx-err):
                return False
            h = 2-s-qx-err-t*radius
            if not (h>0 and (1+radius)*t<a*h
                    and (1+radius)*(v+y*radius)<q('.156')*h):
                return False
        return True

    def small(a):
        if not bounds(2*a)[0]+q('.00012')+err<3*(x-err):
            return False
        prod = q(1)
        for i in range(1,9):
            qx,t,_,_ = bounds(2*a*i/8)
            prod *= (abs(2-val)+qx-x+err).max(t/a)
        threshold = q('.997')*d**8
        if prod<threshold:
            return True
        gamma4 = q(1)
        for i in range(1,13):
            gamma4 *= s+excess(g,u+q(i)/2)-delta
        return prod<threshold*gamma4**2

    if u>q(13) and sign():
        return 'positive'
    if u<q(16):
        for a in (q(1),q('1.3')):
            if small(a):
                return 'norm'
    return None


def verify():
    counts = dict(scalar=0,positive=0,norm=0)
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
    two(lo,hi,q(5),q(176))
    print("PASS boxes",counts,flush=True)
    bands()



# N, saving
rows = [
    (10**7,'.000034'),
    (2*10**7,'.000068'),
    (5*10**7,'.000093'),
    (10**8,'.000104'),
    (10**9,'.000120'),
    (10**10,'.000123')
]


def bands():
    for N,rate in rows:
        c = q(rate)
        assert N>=n0
        count = [0]
        pow23 = q(N)**(q(2)/3)
        def gain(g,h,depth=0):
            x = g.union(h)
            mu,s = constants(x)
            j = s/(2-s)+q('.67')*(20*q(N).log()/N).sqrt()
            y = x+q(0).union(alpha)
            v = q(0).union(w)
            t = (1-2*v)*(1-4*v)
            u = y*(1+y-3*v)
            deriv = (1+2*y-3*v)*t/(2*u.sqrt()*(4*u+t)**(q(3)/2))
            cost = (mu-q(8)/N)*(j*s.log()+((2-s)/d).log())
            cost -= (q('1.30')/pow23+q(2)/N)*q(20).log()+(1500*pow23).log()/N
            if cost>c and j<q('.225') and 2*s.sqrt()*deriv>q('1.26'):
                count[0] += 1
                return
            assert depth<24,(N,g,h,cost,deriv)
            mid = (g+h)/2
            gain(g,mid,depth+1)
            gain(mid,h,depth+1)
        gain(q('.060'),q('.078'))
        print("PASS from",N,"saving",rate,"boxes",count[0])


def rates():
    kg = 1/q(3).sqrt()-q(1)/2
    pg = q('.062161343')
    for name,g in [('kissing',kg),('packing',pg)]:
        mu,s = constants(g)
        value = (1+g)*(1+g).log()-g*g.log()
        if name=='packing':
            value += ((1-s.sqrt())/2).log()/2
        saving = mu*(s/(2-s)*s.log()+((2-s)/d).log())
        print(name,'saving in natural logs',saving.str(28))
        print(name,'upper rate in bits',((value-saving)/q(2).log()).str(28))


if __name__=='__main__':
    verify()
    rates()
