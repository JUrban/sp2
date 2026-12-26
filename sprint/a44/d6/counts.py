"""Independent D6 cap calculations using a decreasing second derivative."""
from core import *

def diagonal(j):
    f = P()
    sums = sum(A[1:],A[0])
    for i,x in enumerate(phi[j]):
        f += x*z[0,i]
        for k,y in enumerate(phi[j]):
            f += x*sums[i,k]*y/2
    for layer in B[j:]:
        f += sum(layer[0].entries())/6
    return f

D = list(map(diagonal, range(4)))

@cache
def cap(a):
    assert a>=2
    if a**2>=4*R2: return P()
    w = 8*arb.pi()**2/15
    x = arb(a)/(2*arb(R2).sqrt())
    b = (arb(R2)-a*a/4).sqrt()
    y = b/arb(R2).sqrt()
    integral = x.acos()
    for j in range(2,7,2):
        integral = ((j-1)*integral-x*y**(j-1))/j
    val = w*R2**3*integral
    first = -w*b**5/2
    second = 5*w*a*b**3/8
    return P([v.upper().fmpq() for v in (val,first,second/2)])(X-a)

def cellcheck(polys,a,b,u,v):
    degree = len(polys)-1
    def visit(lo,hi,Y,k):
        assert k<64,(lo,hi)
        vals = tensor([polys[0]-cap(lo),*polys[1:]],lo,hi,6)*Y
        if min(vals.entries())>=0: return 1
        if degree and k%2==0:
            return sum(visit(lo,hi,Y*T.transpose(),k+1) for T in halves(degree))
        m = (lo+hi)/2
        return visit(lo,m,Y,k+1)+visit(m,hi,Y,k+1)
    return visit(a,b,tensor(G[:degree+1],u,v,degree).transpose(),0)

def li_diag():
    for k in range(4):
        n = cellcheck([-D[k]],ends[k],min(ends[k+1],radmax),Q(0),Q(0))
        print('Li (D)',k,n,flush=True)

def cost(m,v):
    row = M([v])
    return (row*m.inv()*row.transpose())[0,0]

def check(with_slope=False):
    raw = (witness/'small.json').read_bytes()
    print('tangents',sha256(raw).hexdigest())
    rows = json.loads(raw)
    assert len(rows)==9
    I = [Q(2),near,ends[1],ends[2],middle,ends[3],radmax]
    segments = [0,0,1,2,2,3]
    marks = [(I[s],I[s+1],segments[s],p)
             for p in (90,270) for s in (1,2,3)]
    assert len(marks)==6
    for idx,row in enumerate(rows):
        assert all(type(u)==int for u in row)
        *vec,r = [Q(u,10**14) for u in row]
        marked = idx<6
        assert len(vec)==16*(7 if marked else 1)
        cc = [vec[i:i+16] for i in range(0,len(vec),16)]
        val = loss-cost(A[0],(z-M([cc[0]])).entries())/2
        val -= sum((cost(m,u) for m,u in zip(A[1:],cc[1:])),Q(0))/2
        def polys(j):
            ps = [sum(a*b for a,b in zip(w,phi[j])) for w in cc]
            ps[0] -= D[j]
            return ps
        n=0
        if marked:
            lo,hi,k,p = marks[idx]
            n+=cellcheck([sum(polys(k))-r],lo,hi,0,0)
            for s,j in enumerate(segments):
                a,b = I[s:s+2]
                u = alpha(hi,b)
                f = polys(j)
                if with_slope and s==0: f[0]-=Q(6,1000)*(X-2)
                if b<=middle:
                    n+=cellcheck(f,a,b,-1,c(31))
                    f[0]+=Q(p,10**6)
                    n+=cellcheck(f,a,b,c(31),u)
                else:
                    n+=cellcheck(f,a,b,-1,u)
            val += r
            assert val>Q([1553,1399,1534,4178,4517,4932][idx],10**6)
        else:
            m = idx+72
            for s in (range(6) if m==78 else (0,4,5)):
                a,b = I[s:s+2]
                f = polys(segments[s])
                if s==0:
                    f[0] -= r+c(2)*(X-2)
                if s in (1,2,3):
                    f[0]+=Q(1200,10**6)
                n+=cellcheck(f,a,b,0,0)
            val += m*r
            if m==78: assert r<Q(-1325,10**6)
            if m==80: assert r>Q(2300,10**6)
            assert val>Q([147500,36556,98600][m-78],10**8)
        print('tangent',idx,n,'lower bound',float(val),flush=True)

if __name__=='__main__':
    li_diag()
    check()
