"""Independent D6 near-neighbor polynomial, triple and regular-volume tests."""
from triplepoly import *
import triplevolume
from functools import lru_cache

def regular():
    half = Q(1,2)
    angles = (half,)*3
    norms = (Q(2),)*3
    triplevolume.derivatives()
    regular = triplevolume.hermite_bound(angles,norms,4)*10**6
    pre = triplevolume.simple_bound(angles,norms)[2][-1]*10**6
    assert pre<52 and regular<arb(Q(44026,1000))
    V = transform(li(0),[(half,half)]*3)
    val = V[0,0,0]*10**6
    assert val<-Q(44358,1000)
    T = transform(li(0),[(c(49),c(51))]*3)
    for k in range(3):
        der = max(map(abs,np.diff(T,axis=k).ravel()))*12*50*10**6
        assert der<84
    # Rational checks in the perturbation argument. The geometric inequalities
    # giving these constants are explained in the audit note.
    Z = c(6)
    hinv = Q(5,2)
    abs_xi = Q(53,1000)
    assert hinv*c(2)/(1-hinv*c(2))<abs_xi
    assert 3/(1-hinv*c(2))<c(316)
    assert 2*hinv/(1-hinv*c(2))<c(527)
    assert 2/(1-2*abs_xi)**2<c(251)
    assert 2*abs_xi+c(251)*abs_xi*c(527)<c(85)
    assert 2*c(2)/c(48)<c(10)
    assert Q(9,2)/c(34)-c(85)-c(60)>c(1170)
    assert 2*c(316)/(1-2*abs_xi)<c(710)
    assert 2+4*c(710)<31
    assert Q(12,11)*(half+31*c(17))<c(630)
    R = Q(44026,1000)
    assert c(1170)-52*c(630)/R>c(420)
    assert R*c(420)/(1+c(420)*Z)>140
    assert val+R<-c(31)
    print('regular upper',regular,'Li polynomial',float(val),'derivative',float(der),flush=True)

def repeated(T):
    # Evaluate on (1,u,u) as an exact polynomial, independently of
    # any explicit formula for repeated sites.
    n = T.ncols()
    return sum(T[i*n+j,k]*X**(j+k) for i,j,k in product(range(n),repeat=3))

@lru_cache(maxsize=16384)
def qmin(a,b):
    # Endpoints of both adjoining formulas are considered at a break.
    return min(min(p(max(a,l)),p(min(b,r))) for l,r,p in charges
               if l<=b and r>=a)

def triple_test(W,w,eps,bonus):
    # Full sorted cube in one root, including angular steps and the .5 crossing.
    I = (Q(-1),c(51))
    scale = 2**30
    extended = M(13**2,13)
    for i,j,k in product(range(W.ncols()),repeat=3):
        extended[i*13+j,k] = W[i*W.ncols()+j,k]
    ext = extended+li(0)*10**6
    n = 0
    def visit(T,Y,b,depth=0):
        nonlocal n
        n+=1
        assert depth<104,(b,depth)
        if excluded(b): return
        cost = eps+w*sum(qmin(a,d) for a,d in b)/77
        if b[0][0]>=c(49):
            cost += bonus
        if Q(int(T.max()),scale)<=cost:
            return
        if sum(d for a,d in b)<=c(119) and Q(int(Y.max()),scale)<=cost:
            return
        axis = depth%3
        a,d = b[axis]
        z = (a+d)/2
        for tt,yy,v in zip(split(T,axis),split(Y,axis),[(a,z),(z,d)]):
            visit(tt,yy,b[:axis]+(v,)+b[axis+1:],depth+1)
    assert 9>R2*(3+2*c(119))
    visit(up(transform(W,[I]*3),scale),up(transform(ext,[I]*3),scale),(I,)*3)
    print('angular proof nodes',n,flush=True)

def witness_test(path=witness/'angular.json'):
    raw = path.read_bytes()
    print('angular witness',path.name,sha256(raw).hexdigest(),flush=True)
    data = json.loads(raw)
    scale = data['scale']
    assert scale>0 and data['n']==79
    mats = [read_matrix(m)/scale for m in data['F']]
    g = [Q(t,scale) for t in data['g']]
    w,r = Q(data['w']),Q(data['r'],scale)
    assert 0<=w<=1 and len(g)==14 and min(g)>=0 and len(mats)==7
    for i,m in enumerate(mats):
        check_pd(m,len(mats)-i)
    # Chebyshev T_l from the real part of (x+i sqrt(1-x^2))^l.
    T = [sum(comb(j,2*k)*X**(j-2*k)*(X**2-1)**k for k in range(j//2+1))
         for j in range(len(mats))]
    W = symmetric_power([mats],T)
    a = repeated(W)
    h = a(1)/6+sum(g)/2
    a += sum(v*p for v,p in zip(g,G[1:]))
    for l,u,q in charges:
        nonnegative((1-w)*q+Q(1,1000)-a-r,l,u)
    for size,threshold in [(75,1727),(76,1829),(77,1933),(78,2038),(79,Q(21478,10))]:
        gain = comb(size,2)*(r-Q(1,1000))-size*h-comb(size,3)*Q(49,10**5)
        assert gain>threshold
        print('angular lower',size,gain,float(gain),flush=True)
    triple_test(W,w,Q(49,10**5),c(31))

if __name__=='__main__':
    regular()
    witness_test()
