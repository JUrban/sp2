from tangent import *
def rational(data):
    return [Q(v,10**14) for v in data]
def dot(v,p):
    return sum(a*b for a,b in zip(v,p))
n=45
θ=Q(1,5)
scale=Q(5,2)
lam=Q(3,100)
def check(filename='rowdata.json',scales=[scale]*7,target=Q(550,10**6)):
    rows=json.loads((here/filename).read_text())
    shift=rational(rows[2])
    assert len(shift)==84
    common=[shift[13*l:13*(l+1)] for l in range(6)]
    for l,v in enumerate(common):
        assert shift[78+l]>=quad(col(v),inv[l+1])/(2*n*θ)
    for i,k in enumerate([14,15]):
        z0=rational(rows[i])
        assert len(z0)==13*7+15+7+7+3
        cc=[z0[13*l:13*(l+1)] for l in range(7)]
        bb=[z0[91:106],z0[106:113],z0[113:120]]
        s,r,t=z0[-3:]
        assert (i==1 and t>0) or (i==0 and t<0)
        intercept=M[13,13]/2-quad(z-col(cc[0]),J)/2
        for l in range(1,7):
            intercept-=quad(col(cc[l]),inv[l])/(2*(1-θ)*scales[l])
        for l in range(3):
            intercept-=quad(col(bb[l]),Bs[l][0].inv())*Q(3,2*n)
        intercept+=s+44*r+k*t
        print('row',k,float(intercept))
        assert intercept>target
        for lo,j,hi in [dom[0],dom[4],dom[5]]:
            v=ph[j]
            polys=[dot(c,v) for c in cc]
            polys[0]-=Ds[j]
            for l in range(1,7):
                polys[l]+=dot(common[l-1],v)
                if j==0:polys[l]-=shift[78+l-1]
            ang=sum(dot(bb[l],L) for l in range(j,3)) if j<=2 else Poly()
            if j==0:
                polys[0]-=lam*(X-2)
                args=[(1,1,1,-s),(-1,Q(245,1000),12,-r),(Q(245,1000),Q(28,100),1,Q(5*n,2*10**6)-r),
                      (Q(28,100),Q(35,100),1,Q(35*n,2*10**6)-r),(Q(35,100),Q(42,100),1,Q(110*n,2*10**6)-r),
                      (Q(42,100),Q(49,100),1,Q(110*n,2*10**6)-r-t),(Q(49,100),Q(497,1000),1,Q(25*n,2*10**6)-r-t),
                      (Q(497,1000),Q(1,2),1,-r-t),(Q(1,2),Q(505,1000),1,-r-t)]
            else: args=[(-1,Q(66,100),5,Q(0))]
            for d,e in intervals(lo,hi,1 if j==0 else 4):
                V=bernpolys(polys+[Poly([1])],d,e,6)
                for a,b,m,w in args:
                    for x,y in intervals(a,b,m):
                        poly=ang+w
                        if j==0 and a==Q(1,2):poly+=2*lam*(X-Q(1,2))
                        Z=bernpolys(G[:7]+[poly],x,y,14 if j==0 else 6)
                        test=min((V*Z.transpose()).entries())
                        assert test>=0
if __name__=='__main__':check()
