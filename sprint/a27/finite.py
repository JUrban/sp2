"""Uniform finite-dimensional constants for finite.md. Requires python-flint."""
from window import q, ctx, constants, excess, d

if not __debug__:
    raise RuntimeError("Enable assertions")

ctx.prec = 160
n0 = q(10)**8
w = 1/n0
lo,hi = q('.060'),q('.07802')
alpha = q('.000018')
delta = q('.0012')
mu_min = q('.0004')
mu_max = q('.00068')
smax = q('.253')


def fixed():
    # Dimension and angle ranges, normalization.
    assert q('.078')+alpha+w<hi
    assert 1/((1-2*w)*(1-4*w))<1+q('1e-7')
    assert constants(hi)[1]*(1+q('1e-7'))<smax
    assert constants(q('.06125')+w)[1]*(1+q('1e-7'))<q('.25')
    assert constants(lo)[1]>q('.45')**2
    assert constants(q('.055'))[1]/((1-2*w)*(1-4*w)) < q('.435')**2
    assert (1+q('.055')/q('.005')**2)*(q('1.44')/q('1.45'))**2000<1
    assert 4*(1000*w)*(1+1000*w)/((1-2*w)*(1-4*w))<q('.01')**2
    assert (1+1000*w/q('.19')**2)*(q('1.2')/q('1.45'))**2<1
    assert (1+3*w)*(1+hi)/lo<20
    assert 4*3*2/(q('.45')*q('.000001')*q('.2'))<3*10**8
    assert constants(hi)[0]<mu_max
    assert 2*(mu_max*q('.225')+w)<q('.005')
    assert q('.05')-6*mu_max>q('.045')
    # Bridges for moment ratios.
    assert lo-q('.000031')-3*w>q('.059')
    assert (1/q('.059')**2+1)/2<200
    assert (1-3*q('.000031'))*(1-200*q('.000031')**2)>q('.5')
    assert 1/((1-2*w)*(1-4*w))<1+8*w
    assert 4*(q('.000031')+w)+hi<q('.079')
    # Perturbed weight bounds.
    assert q('.045')-q('3.6')*mu_max>q('.04')
    assert 1/(1-2*w/(q('1.4')*mu_min))/(1-6*w/q('.04'))**11-1<q('.00006')
    r = q('3.6')*mu_max
    assert 2*(2*hi+r)*(1+2*hi+r)/(1-2*r)**2<1
    # Interior comparison for D.
    rho = mu_max/2
    assert q('.045')**2/((1+2*hi)**2*(2*hi-q('.045'))*(1+2*hi)*(1+4*hi)*(2+4*hi))>q('.003')
    assert smax+q(36)/6<7
    assert q(1)/3+mu_max*(4+1+1+1+2/q('.045'))<q('.38')
    assert 7/(1-q('.38')/2)+1<10
    assert (1+rho/q('.045'))**2*(1+rho)**2/((1-q(1)/6)*(1-rho))<q('1.25')
    a = q('.0006')/q('.003')
    assert 4*w/mu_min*(q('.25')+a)/(1-a)<q('6e-5')
    assert (7+q('.0006'))*q('6e-5')+q('.0006')<delta
    # Finite block errors.
    assert q('6e-5')/q('.39')<q('.00016')
    assert 2*w<q('.01')*mu_min
    assert (mu_min*n0-8)/8>4998
    assert 22*q('.997')**4998<q('.001')
    assert 9*(2*60-50)*1000==175*60**2
    assert 2*hi-175*hi**2/9>q('.037')
    print("PASS angle, moment, perturbation and correction constants")


def scalar(g):
    mu,s = constants(g)
    # Bound (Bb)_p/b_p near the top using just the left ratio.
    z = 2*g-3*mu-2*w
    down = ((z-w)/(1+4*g))**2
    left = down*(1+2*g+z-2*w)*(1-2*w)/((2+4*g)*(3*mu+4*w))
    if not (left>2*s+excess(g,q(5))):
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
    err = q('.00006')*total
    deriv = q('.00016')*total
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
        init = q('.0001')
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
    two(lo,hi,q(5),q(175))
    print("PASS boxes",counts,flush=True)
    bands()



# N, tilt increment, test moment/n, extra input degree/n, saving
rows = [
    (10**8,'.079','.0000304','.0000172','.000020'),
    (2*10**8,'.0563','.0000214','.0000125','.000050'),
    (5*10**8,'.0353','.0000130','.0000086','.000075'),
    (10**9,'.0258','.0000092','.0000064','.000088'),
    (2*10**9,'.0188','.0000064','.0000049','.000097'),
    (10**10,'.0096','.0000027','.0000029','.000109')
]


def bands():
    for N,beta,r,extra,rate in rows:
        t,rr,a,c = map(q,(beta,r,extra,rate))
        p = q(1)/N
        assert N>=n0 and rr+p<q('.000031') and a<=alpha
        gap = 4*a/(1+2*hi)**3-smax*q('1e-7')
        assert gap>q('.000002')+smax*(1/(2*rr*N)+3*p+400*(rr+p)*p)
        # Compare w(x)/x^r below S+.004.
        assert (t-q('.008')/((2-smax)*(2-smax-q('.004'))))*(mu_min-8*p)>rr+p
        # The tail beyond S+.004 is negligible in the test moment.
        loss = 16*(rr+p)+8*p
        tail = 1-(1+loss/q('.2'))**2/(1+q('.004')/smax)
        assert tail*rr*N>1
        assert 4*((rr+p)*N).sqrt()*(-tail*rr*N).exp()<q('.000001')
        # Logarithmic ratio at every degree. S - 4(a+p) <= s^2 < S.
        count = [0]
        def gain(g,h,depth=0):
            mu,s = constants(g.union(h))
            j = s/(2-s)+t
            cost = (mu-8*p)*(j*(s-4*(a+p)).log()+((2-s)/d).log())
            cost -= (a+2*p)*q(20).log()+p*(3*10**8*q(N).sqrt()).log()
            if cost>c and j<q('.225'):
                count[0] += 1
                return
            assert depth<24,(N,g,h,cost)
            mid = (g+h)/2
            gain(g,mid,depth+1)
            gain(mid,h,depth+1)
        gain(lo,hi)
        print("PASS from",N,"saving",rate,"boxes",count[0])


if __name__=='__main__':
    verify()
