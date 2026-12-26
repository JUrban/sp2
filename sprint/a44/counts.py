"""Recompute the radial and integer angular bounds by adaptive rational subdivision."""
from core import *

def read(name):
    raw = (witness/(name+'.json')).read_bytes()
    print(name,sha256(raw).hexdigest())
    def parse(u):
        if type(u)==list: return list(map(parse,u))
        assert type(u)==int
        return Q(u,10**14)
    return parse(json.loads(raw))

def cap_and_diagonal(j):
    pi2 = (arb.pi()**2).upper().fmpq()
    t = ((radius**2-X**2)**2/2).integral()
    f = pi2*(t(radius)-t(X/2))
    sums = sum(A[1:],A[0])
    for i,x in enumerate(phi[j]):
        f += x*z[0,i]
        for k,y in enumerate(phi[j]):
            f += x*sums[i,k]*y/2
    for layer in B[j:]:
        f += sum(layer[0].entries())/6
    return f

D = list(map(cap_and_diagonal, range(4)))
# Also independently check Li's single-neighbor inequality (D).
def check_d():
    for k in range(4):
        nonnegative(-D[k],ends[k],min(ends[k+1],2*radius))

def dot(w,v):
    assert len(w)==len(v)
    return sum(a*b for a,b in zip(w,v))

def cost(m,v):
    row = M([v])
    return (row*m.inv()*row.transpose())[0,0]

def c0(c):
    return loss-cost(A[0],(z-M([c])).entries())/2

def ranges(n,values):
    assert len(values)==n*13
    return [values[13*i:13*i+13] for i in range(n)]

def positive_rows(ps,u,a,b,c,d):
    ax = max(p.degree() for p in ps)
    ay = max(p.degree() for p in u)
    coef = tensor(ps,a,b,ax)*tensor(u,c,d,ay).transpose()
    def visit(m,k):
        if min(m.entries())>=0: return 1
        assert k<40
        if k%2==0:
            return sum(visit(L*m,k+1) for L in halves(ax))
        return sum(visit(m*L.transpose(),k+1) for L in halves(ay))
    return visit(coef,0)

def intervals(k):
    lo,hi = ((2,near), (near,ends[1]), (ends[1],Q(11,5)),
             (Q(11,5),ends[2]), (ends[2],middle), (middle,ends[3]),
             (ends[3],2*radius))[k]
    return (Q(lo),Q(hi),(0,0,1,1,2,2,3)[k])

def check_tangents():
    count = read('tangentb')
    assert len(count)==6
    for i in range(1,5):
        lo,hi,k = intervals(i)
        *vec,r = count[i-1]
        cc = ranges(7,vec)
        val = c0(cc[0])+r-sum(cost(m,c) for m,c in zip(A[1:],cc[1:]))/2
        assert val>Q(870,10**6)
        total = 0
        for j in range(7):
            a,b,l = intervals(j)
            f = [dot(c,phi[l]) for c in cc]
            f[0] -= D[l]
            if j==i:
                nonnegative(sum(f)-r,lo,hi)
            u = alpha(hi,b)
            if j<=4:
                total += positive_rows(f,G[:7],a,b,-1,Q(3,10))
                f[0] += Q(70,10**6)
                total += positive_rows(f,G[:7],a,b,Q(3,10),u)
            else:
                total += positive_rows(f,G[:7],a,b,-1,u)
        print('marked',i,'lower bound',float(val),'boxes',total)
    eta = M([[p(2) for p in phi[0]]])
    a2 = (eta*A[2]*eta.transpose())[0,0]
    assert a2>Q(1,20)
    for n,row in zip([44,46,45],[*count[4:],read('frame')]):
        *c,r = row
        val = c0(c)+n*r
        if n!=45:
            assert val>Q(11548,10**7) and r*(n-45)>0
        else:
            assert val>Q(-46,1000)
        for j in (0,5,6):
            a,b,l = intervals(j)
            f = dot(c,phi[l])-D[l]-r*(j==0)
            if n==45:
                w = dot((eta*A[2]).entries(),phi[l])/a2
                nonnegative(w-int(j==0),a,b)
                f -= w/1000
            nonnegative(f,a,b)
        print('radial',n,'lower bound',float(val))
    assert Q(2,1000)/a2 < Q(1,25)
    for l in range(1,7):
        assert Q(239,25)*Q(2*l+1,l+2) < 18

# Interior value on each open interval. Adjacent checks overlap at endpoints.
cuts = [(-1000,0),(245,5),(280,35),(350,110),(420,110),(490,25),
        (497,0),(500,0),(505,None)]
def check_angle(name='rowdata',scales=(Q(5,2),)*6,threshold=Q(550,10**6)):
    n = 45
    w1,w2,common = read(name)
    av,beta = ranges(6,common[:78]),common[78:]
    assert len(beta)==6 and alpha(near,2*radius)<Q(66,100)
    assert alpha(near,near)<Q(505,1000)
    for l in range(6):
        assert beta[l]>=cost(A[l+1],av[l])/18
    for k,row in [(14,w1),(15,w2)]:
        c = ranges(7,row[:91])
        b0,b1,b2 = row[91:106],row[106:113],row[113:120]
        bs = [b0,b1,b2]
        s,r,t = row[120:]
        assert t*(2*k-29)>0
        val = c0(c[0])+s+44*r+k*t
        val -= sum(cost(m,v)*5/(8*r) for m,v,r in zip(A[1:],c[1:],scales))
        val -= sum(cost(m[0],v)/30 for m,v in zip(B,bs))
        assert val>threshold
        total = 0
        for j in (0,5,6):
            d,e,l = intervals(j)
            ps = [dot(c[0],phi[l])-D[l]]
            for i in range(6):
                ps.append(dot(c[i+1],phi[l])+dot(av[i],phi[l])-beta[i]*(j==0))
            extra = sum((dot(v,L[:len(v)]) for v in bs[l:]),P())
            if j:
                total += positive_rows(ps+[P([1])],G[:7]+[extra],d,e,-1,Q(66,100))
                continue
            ps[0] -= 3*(X-2)/100
            nonnegative(sum(ps)+extra(1)-s,d,e)
            for (x,w),(y,_) in zip(cuts,cuts[1:]):
                h = extra-r-t*(x>=420)+Q(n*w,2*10**6)
                if x>=500:
                    h += 6*(X-Q(1,2))/100
                total += positive_rows(ps+[P([1])],G[:7]+[h],d,e,Q(x,1000),Q(y,1000))
        print('angular',k,'lower bound',float(val),'boxes',total)

if __name__=='__main__':
    check_d()
    check_tangents()
    check_angle()
