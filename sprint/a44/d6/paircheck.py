"""Independent pair signs. Arb balls throughout subdivision. No NumPy."""
from core import *
from flint import arb_mat as AM
from itertools import combinations_with_replacement
from collections import Counter

def symmetrized(layer,basis=L):
    # Repeated argument triple. Two of the anchor choices coincide.
    v = P()
    for l,m in enumerate(layer):
        n = len(layer)-l
        for i in range(n):
            for j in range(n):
                poly = (1-X**2)**l * basis[i]*basis[j]
                if not l:
                    poly += basis[i]+basis[j]
                v += m[i,j]*poly/3
    return v

H = list(map(symmetrized,B))
pi = arb.pi()
all_stats = Counter()

def moments(h,h1,k,u):
    # Plane radius sqrt(c2) from h. Start ordinate y from h1.
    c2 = R2-h**2
    y2 = (k-h1*u)**2/(1-u*u)
    assert 0<y2 and k>h1*u
    if y2>=c2:
        return arb(0),arb(0),arb(0)
    b,y = arb(c2).sqrt(),arb(y2).sqrt()
    i0 = b-y
    i1 = c2*i0-(b**3-y**3)/3
    i2 = c2**2*i0-2*c2*(b**3-y**3)/3+(b**5-y**5)/5
    wedge = R2**3*((b/h).atan()-(y/h).atan())-h*(R2**2*i0+R2*i1+i2)
    return wedge,pi**2*i2/4,c2-y2

def vol(d,e,u):
    if u<=0:
        return arb(0)
    h,k = d/2,e/2
    return pi**2/12*(moments(h,h,k,u)[0]+moments(k,k,h,u)[0])

def angular(d,e,u):
    w = moments(d/2,d/2,e/2,u)[2]
    return (pi**2/12)*w**3/arb(1-u*u).sqrt()

def radial(d,D,e,u):
    return -moments(d/2,D/2,e/2,u)[1]

def initial(box,j,k,payment):
    (d,D),(e,E),(u,U) = box
    v = tensor(phi[j],d,D,3)
    w = tensor(phi[k],e,E,3)
    deg = max(14, 2*[12,8,6,0][max(j,k)])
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
    assert alpha(Q(2),Q(2),middle)>c(36)
    assert alpha(near,near)<c(51)
    assert alpha(near,middle)<c(58)
    assert alpha(middle,middle)<c(62)
    N = (Q(2),near)
    Mids = [(near,ends[1]),(ends[1],ends[2]),(ends[2],middle)]
    n=0
    extra = [(a,b,P([c(p)])) for a,b,p in [
        (c(-100),c(22),0),(c(22),c(25),40),(c(25),c(26),50),
        (c(26),c(30),120),(c(30),c(48),1000)]]
    extra += [(c(48),c(50),700*(c(50)-X)),(c(50),c(51),P())]
    for a,b,h in charges:
        for lo,hi,p in extra:
            l,r=max(a,lo),min(b,hi)
            if l>=r or not h+p: continue
            if r>c(36):
                assert max((h+p)(l),(h+p)(r))<=59
            n+=verify_box((N,N,(l,r)),0,0,(h+p)/10**6,Q(2))
    print('near-near direct leaves',n,flush=True)
    lo,hi = alpha(Q(2),Q(2),middle),alpha(near,near,near)
    assert lo>=c(36) and hi<=c(51)
    n = verify_box((N,N,(lo,hi)),0,0,P([Q(239,10**6)]),near,middle)
    for j,d in enumerate(Mids):
        n += verify_box((N,d,(c(31),c(58))),0,j,P([Q(135,10**6)]),near)
    for (j,d),(k,e) in combinations_with_replacement(enumerate(Mids),2):
        n += verify_box((d,e,(c(31),c(62))),j,k,P([Q(90,10**6)]),near)
    print('transfer leaves',n,'payment leaves',dict(all_stats),flush=True)

if __name__=='__main__':
    new_payments()
