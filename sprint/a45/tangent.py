"""Verifies the linear count inequalities against Li's D6 data."""
from common import *
def D0(j):
    v=ph[j]
    return (sum(bil(v,m,v) for m in As)/2+
            sum(M[i,16]*v[i] for i in range(16))+
            sum(sum(shell[0].entries()) for shell in Bs[j:])*Q(1,6))
Ds=[D0(j) for j in range(4)]
dmax=Q(258457,100000)
assert 4*R2<dmax**2
dom=[(Q(2),0,A),(A,0,breaks[1]),(breaks[1],1,breaks[2]),
     (breaks[2],2,B),(B,2,breaks[3]),(breaks[3],3,dmax)]
def intervals(lo,hi,n):
    for i in range(n):
        yield (lo+(hi-lo)*Q(i,n),lo+(hi-lo)*Q(i+1,n))
def quad(v,W):
    return (v.transpose()*W*v)[0,0]
def col(v):
    return Mat([v]).transpose()
J=As[0].inv()
z=col([M[i,16] for i in range(16)])
inv=[m.inv() for m in As[:7]]
def cosine(d,e,t=Q(2)):
    return (d*d+e*e-t*t)/(2*d*e)
def ceil(x):
    return Q(int((x*10**20).upper().ceil().unique_fmpz()),10**20)
@lru_cache(maxsize=4096)
def cap(a,b):
    # Taylor upper bound on the cap on [a,b]
    assert 2<=a<b<=dmax
    w=arb.pi()**2*8/15
    if b*b>=4*R2:
        # monotone
        assert a*a<4*R2
        return Poly([ceil(S(arb(a),w))])
    t=arb(b)
    W=R2-t*t/4
    f=[S(t,w),w/2*W**2*W.sqrt(),5*w*t/16*W*W.sqrt(),
        5*w/48*(t*t-R2)*W.sqrt(),5*w*t/256*(t*t-3*R2)/W.sqrt()]
    return Poly([ceil(x) for x in f])(b-X)
def S(d,w):
    h=d/2
    return w*(5*R2**3/16*(h/arb(R2).sqrt()).acos()
        -h*(R2-h*h).sqrt()/48*(33*R2**2-26*R2*h**2+8*h**4))

def check():
    rows=json.loads((here/'small.json').read_text())
    assert len(rows)==9
    mark=[(lo,j,hi,p) for p in (90,270) for lo,j,hi in dom[1:4]]
    for k,row in enumerate(rows):
        marked=k<6
        deg=6 if marked else 0
        assert len(row)==16*(deg+1)+1
        data=[Q(v,10**14) for v in row]
        r=data[-1]
        cc=[data[16*l:16*(l+1)] for l in range(deg+1)]
        intercept=M[16,16]/2-quad(z-col(cc[0]),J)/2
        for l in range(1,deg+1):
            intercept-=quad(col(cc[l]),inv[l])/2
        if not marked:
            n=[78,79,80][k-6]
            if n==78: assert r<Q(-1325,10**6)
            if n==80: assert r>Q(2300,10**6)
            intercept+=n*r
        else:intercept+=r
        for i,(lo,j,hi) in enumerate(dom):
            if not marked and i in (1,2,3) and k!=6:continue
            v=ph[j]
            polys=[sum(q*f for q,f in zip(c,v)) for c in cc]
            polys[0]-=Ds[j]
            if not marked and i==0:polys[0]-=r+Q(2,100)*(X-2)
            if marked and i==0:polys[0]-=Q(6,1000)*(X-2)
            if not marked and i in (1,2,3):polys[0]+=Q(1200,10**6)
            if marked:
                u=cosine(mark[k][2],hi)
                args=[(-1,u,Q(0))]
                if i<4:args=[(-1,Q(31,100),Q(0)),(Q(31,100),u,Q(mark[k][3],10**6))]
            else: args=[(0,0,Q(0))]
            for d,e in intervals(lo,hi,48):
                V=bernpolys([polys[0]-cap(d,e)]+polys[1:],d,e,6)
                for a,b,y0 in args:
                    for x,y in intervals(a,b,4 if marked else 1):
                        Z=bernpolys(G[:deg+1],x,y,deg)
                        delta=min((V*Z.transpose()).entries())+y0
                        assert delta>=0,(k,d,e,x,y,float(delta))
            if marked and i in (1,2,3) and j==mark[k][1]:
                lo,_,hi,_=mark[k]
                for a,b in intervals(lo,hi,48):
                    assert min(bernpolys([sum(polys)-r-cap(a,b)],a,b,6).entries())>=0
        print('count',k,float(intercept))
        assert intercept>Q([1553,1399,1534,4178,4517,4932,1475,365,986][k],10**6)
if __name__=='__main__':check()
