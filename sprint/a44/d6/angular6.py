"""Independent D6 near-neighbor polynomial, triple and regular-volume tests."""
from triplepoly import *
import triplevolume
from functools import lru_cache

def regular():
    half = Q(1,2)
    angles = (half,)*3
    norms = (Q(2),)*3
    triplevolume.derivatives()
    regular = triplevolume.hermite_bound(angles,norms,6)*10**6
    pre = triplevolume.simple_bound(angles,norms)[2][-1]*10**6
    assert pre<52 and regular<arb(Q(44025,1000))
    V = transform(li(0),[(half,half)]*3)
    val = V[0,0,0]*10**6
    assert val<-Q(443582,10000)
    T = transform(li(0),[(c(48),c(51))]*3)
    for k in range(3):
        der = max(map(abs,np.diff(T,axis=k).ravel()))*12*100*10**6/3
        assert der<119
    # Rational checks in the perturbation argument. The geometric inequalities
    # giving these constants are explained in the audit note.
    Z = c(9)
    hinv = Q(5,2)
    abs_xi = Q(84,1000)
    contraction = 1-hinv*c(4)
    assert hinv*c(3)/contraction<abs_xi
    assert 2/contraction<c(223)
    assert 2*hinv/contraction<c(556)
    assert 2/(1-2*abs_xi)**2<c(289)
    assert 2*abs_xi+c(289)*abs_xi*c(556)<c(152)
    assert 2*c(4)/c(46)<c(18)
    assert Q(9,2)/c(34)-c(152)-c(68)>11
    assert 2*c(223)/(1-2*abs_xi)<c(537)
    assert 2+4*c(537)<24
    assert Q(12,11)*(half+24*c(17))<5
    R = Q(44025,1000)
    assert 11-52*5/R>5 and 5*R/(1+5*Z)>150
    assert val+R<-Q(3332,10000)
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
        nonnegative((1-w)*q+Q(2,10000)-a-r,l,u)
    for size,threshold in [(75,1727),(76,1829),(77,1933),(78,2038),(79,Q(21573,10))]:
        gain = comb(size,2)*(r-Q(2,10000))-size*h-comb(size,3)*Q(4,10000)
        assert gain>threshold
        print('angular lower',size,gain,float(gain),flush=True)
    triple_test(W,w,Q(4,10000),c(31))

if __name__=='__main__':
    regular()
    witness_test()
