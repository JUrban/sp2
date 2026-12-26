"""Finite codes and transfer. Uses exact cap residues and no numerical search."""
from math import prod
from collections import Counter
from params import A, Q, D, ball, lines, literal, m, secant
if secant:
    from secant.witness import subdivisions
else:
    from witness import subdivisions

eps = Q("1e-9")
eta = Q("1.001e-8")
n = 2*m+1
classic = [tuple(map(Q,row)) for row in literal("caps.py","classic")]
groups = [(Q(x),Q(y),tuple(map(Q,v))) for x,y,v in literal("capvals2.py","rows")]
caps = classic+[(x,y) for x,y,v in groups]
assert len(classic)==9 and len(groups)==752
assert all(0<x<X<1 and 0<Y<y for (x,y),(X,Y) in zip(caps,caps[1:]))
assert caps[0][0]==Q(".3184") and caps[-1][0]==Q(".94")
assert 1+ball(caps[0][0]).log()+ball(caps[0][1]) < A("1e-5")
saved = {}

def margin(tag, value, coord):
    assert value>0, (tag,value,coord)
    val=value.lower()
    if tag not in saved or val < saved[tag][0]:
        saved[tag] = val, coord

def H(t):
    return (1+t)*(1+t).log()-t*t.log()

def verify_caps():
    w=30000
    assert (w+2) < Q("1.6e-8")*n and 1+ball(w/eps).log()<m*ball(eps)
    for x,y in classic:
        u=ball(1-Q(".3183")/x)
        a=((1-u*u).rsqrt()-1)/2+A("3e-8")
        t0=a-A("1.6e-8")
        assert 0<u<1 and 0<t0<a<A(".25") and H(a)<1
        trial = 2*(1-A(5)/w**2)*(t0*(1+t0)).sqrt()/(1+2*a)
        margin("classical spectral", trial-u-ball(eps), x)
        margin("classical entropy", 1+ball(x).log()+ball(y-eps)-2*H(a), x)
    w=10000
    assert 2*w+10 < eta*n
    assert H(A(".25"))<1 and A(2000001).log()<15
    assert (8*8*w**3*ball(1/eps))*A(75).exp() < 10**80
    assert A(10**80*n**3).log() < m*ball(eps)
    assert 6 < n*eps
    count=Counter()
    for x,y,v in groups:
        r=len(v)//2
        count[r]+=1
        assert r in (1,2,3) and len(v)==2*r
        a,b=v[:r],v[r:]
        assert a[0]<Q(".25") and b[-1] > Q("5e-7")+eta
        assert all(i-j>eta for i,j in zip(a,b))
        assert all(j-i>eta for i,j in zip(a[1:],b))
        assert all(j-2*i>eta for i,j in zip(b[1:],b))
        full = a+tuple(-1-u for u in a)+(Q(0),)
        minor = b+tuple(-1-u for u in b)
        probs=[]
        for i,d in enumerate(full[:-1]):
            numer=[abs(d-t)-eta for t in minor]
            denom=[abs(d-t)+eta for j,t in enumerate(full) if i!=j]
            assert min(numer)>0 and min(denom)>2*eta
            probs.append(prod(numer)/prod(denom))
        trial = sum(ball(probs[i]*probs[i+r]).sqrt() for i in range(r))
        trial *= ball(2*(1-Q(5,w*w)))
        target = 1-Q(".636615")/(2*x)
        assert 0<target<1
        cost = sum(H(ball(i))-H(ball(j)) for i,j in zip(a,b))
        margin("orthogonal spectral", trial-ball(target+eps), x)
        margin("orthogonal entropy", 1+ball(x).log()+ball(y-eps)-2*cost, x)
    print("orthogonal row counts", sorted(count.items()))

D0=ball(D)
R0=(1+D0*D0).sqrt()
g=(1+R0-D0)/4
short_cost=A("1e-5")
limit=A("-1e-6")
distances=[(ball(e),ball(y)) for (_,e),(y,_) in zip(caps,caps[1:])]

def verify_residual(p,h,W,tag):
    k=h+g
    assert k>0 and k<2
    direct=W+(k/h).log()+short_cost-p*h*h/k
    margin("direct",limit-direct,tag)
    offset=W-h.log()
    margin("last",limit-offset-ball(caps[-1][1]),tag)
    for j,(e,y) in enumerate(distances):
        t=k*y
        rate=1+t.log()-t if t<1 else A(0)
        margin("cap transfer", limit-offset-e-rate, (tag,j,caps[j][0]))

def verify_transfer():
    assert 4*Q(".15") < Q(".6366")
    b,B,l,r = lines[0]
    assert (l,r)==(Q(".15"),caps[0][0])
    for y in (l,r):
        margin("short direct", -A(".001")-short_cost-
               (ball(B+b*y-1)-ball(y).log()), y)
    b,B,cut,_=lines[1]
    assert cut==Q(".45") and any(x==cut for x,e in caps)
    assert 1/cut>b and 1/r-b<4
    for (x,e),(y,_) in zip(caps,caps[1:]):
        if x>=cut:
            break
        margin("short cap", ball(-Q(".001")-B-b*y-e), x)

    assert len(subdivisions)==len(lines)-1
    count=0
    for (b,B,l,r),values in zip(lines[1:],subdivisions):
        assert cut==l<r
        for depth,j in values:
            p=cut
            cut += (r-l)/2**depth
            h=ball(Q(j,5000))
            C=h-g
            assert 0<C<A("1.2")
            slopes=[ball(B-1)+(ball(b)+C)*ball(t)-ball(t).log() for t in (p,cut)]
            W=max(w.upper() for w in slopes)
            verify_residual(ball(p),h,W,(p,cut,j))
            count+=1
        assert cut==r
    assert cut==6 and count==(299 if secant else 149)
    verify_residual(A(6),g,A(".28").log(),"tail")
    print("finite subintervals", count)

def off_axis():
    assert 2/A.pi()*(1-A("7e-6"))>A(".636615")
    rate=A("1.23")
    assert D0/R0>A(".897") and R0<A("2.265")
    assert R0-D0<A(".233") and A("1.01")*A(".233")<A(".236")
    assert A(".99")**2>A(".236")
    assert 2*R0>1+A("1.01") and D0>A("2.02")
    assert A("1.2")*A(".233")<(D0-1-A(".005"))/2
    assert rate*A(".99")+1>D0+A(".01")
    assert A(".99")*A("1.897")*rate>A("2.309")>D0+R0-2+A(".01")
    assert 1+760*4*m*(1+2*m)+4*m*(2*m+2) < 10**4*m*m
    assert 300*40*8*10**4<10**12
    assert 40*(1+760*4*m*(1+4*m)) < 10**12*m**4
    assert A(10**12*m**5).log() < A("1e-7")*m
    assert 2*(1+A(".236")**3)*(1+(-A(".0001")*m).exp())<3
    assert 8*10**9 < 300**4

if __name__=="__main__":
    verify_caps()
    verify_transfer()
    off_axis()
    for name,(value,location) in saved.items():
        print(name, value.str(12), location)
