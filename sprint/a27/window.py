"""Directed interval checks for the variant in window.md, using python-flint."""
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")

ctx.prec = 128
q = arb
d = q('1.10')
gl, gh = q('.060'), q('.078')


def constants(g):
    return g*g/9, 4*g*(1+g)/(1+2*g)**2


def excess(g,u):
    # W - sigma^2 at z = 2g - mu*u
    mu = g*g/9
    c = 2-g*u/9
    z = g*c
    return 9*c*c*(1+z)**2/((1+2*g)**2*u*(1+mu*u)*(1+2*g+z)*(2+2*g+z))


def scalars(g):
    mu, s = constants(g)
    j = s/(2-s) + q('.0001')
    saving = mu*(j*s.log()+((2-s)/d).log())
    if not (saving>q('.00012') and j<q('.15') and mu<q('.00068')):
        return False
    # High indices. Lower bound each of the last eight groups of M/4 steps.
    w7 = s+excess(g,q(7))
    prod = q(1)
    for i in range(1,9):
        prod *= s+excess(g,7+q(i)/2)
    return (1+2/w7)**4<d**4*prod


def local(g,u):
    mu,s = constants(g)
    c = 2-g*u/9
    z = g*c
    if not z>0:
        return None
    d1,d2,d3 = 1+mu*u,1+2*g+z,2+2*g+z
    x = excess(g,u)
    w = s+x
    wm = 9*c*c*d1*d2/(u*d3*(1+2*z)**2)
    wp = (1+z)**2*d3*mu*u/((1+2*z)**2*d1*d2)
    lam = 1/u+mu*(4/(1+2*z)+1/d3+1/d2+1/d1)
    lm,lp = lam+2*mu/z,lam+2*mu/(1+z)
    if not (lm*q('3.2')<1 and lp*q('3.2')<1):
        return None

    def bounds(b,deriv=False):
        # Taylor disk radius b*mu. qx = W(z+b*mu)-s.
        r = b*mu
        qx = x*(1+r/z)**2*(1+r/(1+z))**2/(
            (1-b/u)*(1-r/d1)*(1+r/d2)*(1+r/d3))
        bm,bp = wm/(1-b*lm),wp/(1-b*lp)
        total = bm+bp
        if not deriv:
            return qx-x, total
        diff = bm*lm/(1-b*lm)+bp*lp/(1-b*lp)
        slope = qx*(1/(u-b)+mu*(2/(z+r)+2/(1+z+r)
                                      +1/(d1-r)-1/(d2+r)-1/(d3+r)))
        return qx,total,slope,diff

    def sign():
        a = q('1.6')
        for i in range(1,9):
            b = 2*a*(9-i)/8
            delta = q('.039')*i
            qx,t,v,y = bounds(b,True)
            if i==1 and not qx<2*x:
                return False
            h = 2-s-qx-t*delta
            if not (h>0 and (1+delta)*t<a*h
                    and (1+delta)*(v+y*delta)<q('.156')*h):
                return False
        return True

    def small(a):
        prod = q(1)
        for i in range(1,9):
            change,t = bounds(2*a*i/8)
            prod *= (abs(2-w)+change).max(t/a)
        if prod<d**8:
            return True
        gamma4 = q(1)
        for i in range(1,13):
            gamma4 *= s+excess(g,u+q(i)/2)
        return prod<d**8*gamma4**2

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
        if scalars(a.union(b)):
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
        assert depth<38, (a,b,c,e)
        if (b-a)*600>e-c:
            mid = (a+b)/2
            two(a,mid,c,e,depth+1)
            two(mid,b,c,e,depth+1)
        else:
            mid = (c+e)/2
            two(a,b,c,mid,depth+1)
            two(a,b,mid,e,depth+1)

    assert q(2)*gh<1
    assert 9*(2*60-50)*1000 == 175*60**2
    assert 2*gl-175*gl**2/9>q('.0499')
    assert 2*gh-175*gh**2/9>q('.037')
    one(gl,gh)
    two(gl,gh,q(5),q(175))
    print("PASS boxes",counts,flush=True)


def endpoints():
    def entropy(g):
        return (1+g)*(1+g).log()-g*g.log()
    def saving(g):
        mu,s = constants(g)
        return mu*((s/(2-s)+q('.0001'))*s.log()+((2-s)/d).log())
    def bits(v):
        return v/q(2).log()
    kg = 1/q(3).sqrt()-q(1)/2
    pg = q('.062161343')
    pack = entropy(pg)+((1-constants(pg)[1].sqrt())/2).log()/2
    assert gl<kg<gh and gl<pg<gh
    assert bits(entropy(kg)-saving(kg))<q('.401158311')
    assert bits(pack-saving(pg))<q('-.599242331')
    for name,g,value in [('kissing',kg,entropy(kg)),('packing',pg,pack)]:
        print(name,'saving in natural logs',saving(g).str(28))
        print(name,'upper rate in bits',bits(value-saving(g)).str(28))


if __name__=='__main__':
    endpoints()
    verify()
