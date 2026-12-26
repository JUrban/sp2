"""Independent pair signs. Arb balls throughout subdivision. No NumPy."""
from core import *
from cliques import edge, y, t
from counts import cuts
from flint import arb_mat as AM
from itertools import combinations_with_replacement
from collections import Counter

def symmetrized(layer):
    # Repeated argument triple. Two of the anchor choices coincide.
    v = P()
    for l,m in enumerate(layer):
        n = len(layer)-l
        for i in range(n):
            for j in range(n):
                poly = (1-X**2)**l * L[i]*L[j]
                if not l:
                    poly += L[i]+L[j]
                v += m[i,j]*poly/3
    return v

H = list(map(symmetrized,B))
pi = arb.pi()
all_stats = Counter()

def moments(h,h1,k,u):
    # Plane radius sqrt(c2) from h. Start ordinate y from h1.
    c2 = radius**2-h**2
    y2 = (k-h1*u)**2/(1-u*u)
    assert 0<y2 and k>h1*u
    if y2>=c2:
        return arb(0),arb(0),arb(0)
    w = arb(c2-y2).sqrt()
    tan = w/arb(y2).sqrt()
    a = tan.atan()
    # I_l = integral from 0 to a of (sqrt(c2) sin t)^l dt.
    i2 = c2*(a/2-(2*a).sin()/4)
    i4 = c2**2*(3*a/8-(2*a).sin()/4+(4*a).sin()/32)
    wedge = radius**5*(h*tan/radius).atan()-h*(radius**4*a+radius**2*i2+i4)
    return wedge, 2*pi*i4/3, w

def vol(d,e,u):
    if u<=0:
        return arb(0)
    h,k = d/2,e/2
    return 4*pi/15*(moments(h,h,k,u)[0]+moments(k,k,h,u)[0])

def angular(d,e,u):
    w = moments(d/2,d/2,e/2,u)[2]
    return (4*pi/15)*w**5/arb(1-u*u).sqrt()

def radial(d,D,e,u):
    return -moments(d/2,D/2,e/2,u)[1]

def initial(box,j,k,payment):
    (d,D),(e,E),(u,U) = box
    v = tensor(phi[j],d,D,3)
    w = tensor(phi[k],e,E,3)
    deg = max(16, 2*[14,6,6,0][max(j,k)])
    angular = tensor(G+[sum(H[max(j,k):],payment)],u,U,deg)
    vals = M([(v*m*w.transpose()).entries() for m in A]+[[Q(1)]*16])
    return AM(vals.transpose()*angular.transpose()),deg

@cache
def split_matrix(axis,side,degree):
    if axis==2:
        return AM(halves(degree)[side].transpose())
    v = halves(3)[side]
    if axis==0:
        return AM([[v[i//4,j//4] if i%4==j%4 else 0 for j in range(16)] for i in range(16)])
    return AM([[v[i%4,j%4] if i//4==j//4 else 0 for j in range(16)] for i in range(16)])

def linear(a,b,grad0,grad1,n):
    # Use one common affine lower bound by charging the maximum possible
    # midpoint error to every coefficient on this axis.
    center = (grad0+grad1)/2
    err = (grad1-grad0)*(b-a)/4
    return [center*(b-a)*Q(2*i-n,2*n)-err for i in range(n+1)]

def separation_test(values, table, ramp, box, deg, t):
    # On a legal box T=d^2+e^2-2de*u-t^2 >= 0. Seek a fixed c>=0 with
    # every coefficient of the affine error plus c*T nonpositive.
    (d,D),(e,E),(u,U) = box
    v = bern(X,d,D,3)
    w = bern(X,e,E,3)
    r = bern(X**2,d,D,3)
    s = bern(X**2,e,E,3)
    z = bern(X,u,U,deg)
    offs = [arb(a+b-t*t) for a in r for b in s]
    gain = [arb(-2*a*b) for a in v for b in w]
    ys = []
    c = arb(0)
    for i,b in enumerate(table):
        start = i*(deg+1)
        for j,k in enumerate(ramp):
            h = values[start+j]-b-k
            t0 = offs[i]+gain[i]*z[j]
            ys.append((h,t0))
            if not h<=0:
                if not t0<0: return False
                target = (-h/t0).upper()
                if target>c: c=target
    c += arb(Q(1,2**128))
    return c>=0 and all(h+c*g<=0 for h,g in ys)

def verify_box(box,j,k,payment,opposite_low=None,opposite_high=None):
    m0,deg = initial(box,j,k,payment)
    stats = Counter()
    def visit(m,b,depth=0):
        assert depth<78
        (d,D),(e,E),(u,U) = b
        if ((opposite_low and alpha(D,E,opposite_low)<u) or
            (opposite_high and alpha(d,e,opposite_high)>U)):
            stats['omitted']+=1
            return
        vals = m.entries()
        if all(x<=0 for x in vals):
            stats['polynomial']+=1
            return
        if u>=0:
            floor = vol(D,E,u)
            if all(x<=floor for x in vals):
                stats['monotone']+=1
                return
            base = vol(*[(x+y)/2 for x,y in b])
            p = linear(d,D,radial(d,D,e,U),radial(D,d,E,u),3)
            q = linear(e,E,radial(e,E,d,U),radial(E,e,D,u),3)
            r = linear(u,U,angular(D,E,u),angular(d,e,U),deg)
            table = [base+v+w for v in p for w in q]
            if all(x<=table[i//(deg+1)]+r[i%(deg+1)] for i,x in enumerate(vals)):
                stats['affine']+=1
                return
            if (opposite_low and U>alpha(d,e,opposite_low) and
                separation_test(vals,table,r,b,deg,opposite_low)):
                stats['separation']+=1
                return
        axis = max(range(3),key=lambda l:b[l][1]-b[l][0])
        x,z = b[axis]
        y = (x+z)/2
        for s,part in enumerate([(x,y),(y,z)]):
            a = split_matrix(axis,s,deg)
            visit(m*a if axis==2 else a*m,b[:axis]+(part,)+b[axis+1:],depth+1)
    visit(m0,box)
    all_stats.update(stats)
    return sum(stats.values())

def new_payments():
    assert alpha(Q(2),Q(2),middle)>t(350)
    assert alpha(near,near,near)==t(500)
    assert alpha(Q(2),near,middle)>t(340)
    assert alpha(near,middle)<t(580)
    assert alpha(middle,middle)<t(620)
    # Calculate W exactly as a polynomial above 0.221. Across the three
    # roots just above 0.22, upper bound the positive parts by endpoint values.
    for f in y:
        assert f(t(221))>0
        nonnegative(f.derivative(),t(220),edge)
        nonnegative(-f,-1,t(220))
    W = sum(c*f for c,f in zip((208,126,144),y))/15000000
    N = (Q(2),near)
    Mids = [(near,ends[1]),(ends[1],ends[2]),(ends[2],middle)]
    n = 0
    points = sorted(set([220,221,460]+[k for k,_ in cuts if 220<=k<=500]))
    for x,z in zip(points,points[1:]):
        p = next(p for h,p in reversed(cuts) if h<=x)
        extra = W if x>=221 else P([W(t(221))])
        if x>=460:
            extra = (Q(1,2)-X)*Q(225,100000)
        box = (N,N,(t(x),t(z)))
        n += verify_box(box,0,0,extra+Q(p,10**6))
        if x>=350:
            n += verify_box(box,0,0,extra+Q(p+140,10**6),near,middle)
    print('near-near',n)
    p = P([Q(70,10**6)])
    n = 0
    for j,d in enumerate(Mids):
        n += verify_box((N,d,(t(300),t(580))),0,j,p,near)
        n += verify_box((N,d,(t(340),t(580))),0,j,3*p/2,near,middle)
    print('near-middle',n)
    n = 0
    for (j,d),(k,e) in combinations_with_replacement(enumerate(Mids),2):
        n += verify_box((d,e,(t(300),t(620))),j,k,p,near)
    print('middle-middle',n)
    print('payment leaves',dict(all_stats))

if __name__=='__main__':
    new_payments()
