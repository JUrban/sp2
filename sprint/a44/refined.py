"""Additional independent checks for a31/PLUS.md."""
from counts import *
from cliques import edge, t, y
from paircheck import verify_box, all_stats

tau = Q(1145,10**6)
ss = (Q(9,2),8,6,5,Q(9,2),4)
d1,d2 = t(2060),t(2220)
bounds = [near,d1,ends[1],t(2180),d2,ends[2],middle]
tiers = [70,120,120,120,77,77]
segments = [0,0,1,1,1,2]

def new_marks():
    rows = read('tangentd')
    assert len(rows)==len(tiers)==6
    for i,(*vec,r) in enumerate(rows):
        cc = ranges(7,vec)
        val = c0(cc[0])+r-sum(cost(m,c) for m,c in zip(A[1:],cc[1:]))/2
        assert val>tau
        total = 0
        lo,hi = bounds[i:i+2]
        for j in range(7):
            a,b,l = intervals(j)
            f = [dot(c,phi[l]) for c in cc]
            f[0] -= D[l]
            if a<=lo and hi<=b:
                assert l==segments[i]
            u = alpha(hi,b)
            if j<=4:
                total += positive_rows(f,G[:7],a,b,-1,Q(3,10))
                f[0] += Q(70 if j else tiers[i],10**6)
                total += positive_rows(f,G[:7],a,b,Q(3,10),u)
            else:
                total += positive_rows(f,G[:7],a,b,-1,u)
        k = segments[i]
        assert ends[k]<=lo<hi<=ends[k+1]
        nonnegative(sum(dot(c,phi[k]) for c in cc)-D[k]-r,lo,hi)
        print('new mark',i,'lower bound',float(val),'boxes',total)

def new_pairs():
    W = sum(c*f for c,f in zip((208,126,144),y))*Q(2344,24*10**9)
    N = (Q(2),near)
    # Include the entire legal range of the opposite angle for each
    # payment, computed directly from the three length intervals.
    points = sorted(set([220,221,460]+[k for k,_ in cuts if 220<=k<=500]))
    options = [(None,None,0),(near,d1,70),(d1,d2,120),(d2,middle,77)]
    count = 0
    for x,z in zip(points,points[1:]):
        p = next(p for h,p in reversed(cuts) if h<=x)
        extra = W if x>=221 else P([W(t(221))])
        if x>=460:
            extra = (Q(1,2)-X)*t(3)
        for lo,hi,pay in options:
            u,U = t(x),t(z)
            if lo is not None:
                low = alpha(Q(2),Q(2),hi)
                high = alpha(near,near,lo)
                assert t(220)<low<high<=t(500)
                u,U = max(u,low),min(U,high)
            if u<U:
                count += verify_box((N,N,(u,U)),0,0,extra+Q(p+2*pay,10**6),lo,hi)
    print('new near-near',count)
    count = 0
    for lo,hi,k,p in zip(bounds,bounds[1:],segments,tiers):
        count += verify_box((N,(lo,hi),(t(300),t(580))),0,k,P([Q(p,10**6)]),near)
        count += verify_box((N,(lo,hi),(t(340),t(580))),0,k,P([Q(p+35,10**6)]),near,middle)
    print('new near-middle',count)
    print('cumulative payment leaves',dict(all_stats))

def frame():
    eta = M([[p(2) for p in phi[0]]])
    weights = []
    for l,error in [(2,t(215)),(4,t(240))]:
        a = (eta*A[l]*eta.transpose())[0,0]
        weights.append((eta*A[l]).entries())
        weights[-1] = [v/a for v in weights[-1]]
        assert a*error**2>2*tau
    *c,r = read('frame4')
    val = c0(c)+45*r
    T = t(47920)
    assert val>tau-T/1000
    for j in (0,5,6):
        d,e,k = intervals(j)
        p,w = [dot(v,phi[k]) for v in weights]
        nonnegative(w-p,d,e)
        nonnegative(dot(c,phi[k])-D[k]-w/1000-r*(j==0),d,e)
    assert G[2]**2==Q(1,14)+G[2]/3+25*G[4]/42
    norm = T/14+arb((T-45+t(215))**2/3+25*t(240)**2/42).sqrt()
    assert norm<arb(t(5250))
    assert (T+4*t(215))/5<45/ss[0]
    for l in range(2,7):
        U = M([[p[i] for p in G[:l+1]] for i in range(l+1)])
        Y = G[2]*G[l-2]
        parts = (U.inv()*M([[Y[i]] for i in range(l+1)])).entries()
        assert min(parts)>=0 and parts[-1]*45>=ss[l-1]*t(5250)
    print('frame-four intercept',float(val),'norm',float(norm))
    check_angle('xrow',ss,Q(670,10**6))

def volumes():
    a = Q(1,28)
    h,r = t(456),t(400)
    assert t(1400)/(1-t(2800)*a)<t(1560)
    assert r+t(1560)*a<h
    assert r-t(1560)*a>2*h*h*Q(3,4)
    for sign,weight in [(1,t(11350)),(-1,t(9750))]:
        # Reciprocal bounds after multiplication through by the denominator.
        p = (t(2500)+sign*weight*X)*(r-sign*t(1560)*X)-1
        nonnegative(sign*p,Q(0),a)
    var = ((t(11350)+t(9750))*X/2)**2
    nonnegative(20*(1-2*X)*(t(2500)+35*X)-8*((t(2500)+t(11350)*X)**2+var),Q(0),a)
    z = t(949)
    assert z<2/(1+(arb(1)+t(225)).sqrt())
    costs = [t(800),4*t(230),Q(9,2)*h/t(90),t(90)*35/z]
    assert sum(costs)<28 and all(0<=c*a<1 for c in costs)
    assert 2*h/4<t(230)
    assert Q(5591,10000)**2>Q(5,16)
    base = 2*t(90)**4*t(300)*z**4/(945*Q(5591,10000)*r**4)
    v,g = Q(236,10**8),Q(2344,10**9)
    assert base>v
    detmin = (Q(1,2)-4*(Q(1,2)-edge))**5
    lammin = 2-radius**2
    cap5 = (radius**2-Q(5,3))**5/(2**5*120*lammin**5*arb(detmin).sqrt())
    assert cap5<arb(Q(11,10**9))
    assert g<=v-Q(7,5)*Q(11,10**9)
    assert 5600*g/24+28*v*36<t(3)
    assert (4800*g/24+t(120)/45)*17/4+28*v*204<t(30)
    assert 4880*g/24+Q(670,10**6)>tau
    print('four-cap constant',float(base),'five-cap upper',float(cap5))
    V = 8*arb.pi()**2/15
    crop = radius**5*V-loss+tau
    assert crop>arb(Q(1043611684706035,10**14))
    assert V/crop<arb(Q(504381954615335,10**15))
    assert V/crop*Q(124999,125000)<arb(Q(504377919559698,10**15))
    print('new crop',crop)
    print('alone',V/crop)
    print('p=8e-6',V/crop*Q(124999,125000))

if __name__=='__main__':
    new_marks()
    frame()
    volumes()
    new_pairs()
