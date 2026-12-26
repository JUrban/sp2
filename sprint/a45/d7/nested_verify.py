"""Two signed angular corrections with distinct radial supports."""
if not __debug__:raise RuntimeError("Assertions required")
from auxiliary import *
import qcheck
def one_kernel(file,mark,lo,hi,share,tol):
    blocks,g,mu,m=unpack(file)
    assert m>2 and len(blocks)==7 and len(g)==12
    d=12
    ch=cheby(6)
    for j,M in enumerate(blocks):
        if j==0:
            positive_definite(M)
            continue
        n=M.nrows()
        T=Mat([[f[i] for i in range(n)] for f in ch[:n]])*Mat([[f[i] for i in range(n)] for f in L[:n]]).inv()
        C=T.transpose()*M*T
        B=Bs[mark][j]
        assert B.nrows()>=n
        H=Mat([[C[u,v] if max(u,v)<n else Q(0) for v in range(B.nrows())] for u in range(B.nrows())])
        positive_definite(B*10**6+H)
    W,a,c=polynomial(blocks,g,d)
    f=a-sum(u*h for u,h in zip(g,G[1:]))
    coeffs=[]
    t=f
    for i in range(12,-1,-1):
        alpha=t[i]/G[i][i]
        coeffs.insert(0,alpha)
        t-=alpha*G[i]
    assert not t
    v=[int(i in (0,4,8)[:mark+1]) for i in range(14)]
    def gain(n):
        J=Q(n-2,m-2)
        h=[(J-1)*u+J*x for u,x in zip(coeffs[1:],g)]
        if n in (lo,hi):
            for l,r in enumerate(h,1):
                positive_definite(As[l]*10**6*share+col(v)*col(v).transpose()*r)
        return comb(n,3)*tau-n*(f(1)/6+sum(h)/2)+comb(n,2)*(J-1)*coeffs[0]
    tau=mu-Q(tol,10**6)
    gains={k:gain(k) for k in range(lo,hi+1)}
    print('signed mark',mark,float(mu),float(c),float(coeffs[0]),flush=True)
    U=combine(W,a/(m-2))
    U[0,0,0]+=tau
    return gains,U
def certificates(prefix="nested",lo=2,cap=185,tol=25):
    assert 2<=lo<=144 and 132<=cap<=220
    lam=Q(1,10)
    alpha=(0,35,120)
    coeff=qcheck.qs()
    assert 8*(1-Q(1,20))>breaks[4]**2
    for i,p in enumerate(coeff):qcheck.check(i,p)
    G0,U0=one_kernel(prefix+"0.json",0,lo,144,lam,0)
    G2,U2=one_kernel(prefix+"2.json",2,132,cap,1-lam,tol)
    alpha=[Q(i,10**5) for i in alpha]
    eps=Q(1,1000)
    def mod(s,t,A):
        H=add(U2,A)
        H[0,0,0]-=alpha[s]+eps
        k=10**6*((414-cap)*prices[2]+((220-cap)*prices[1] if s<2 else 0))/(cap-2)
        for i,j in enumerate(t):
            if j==7:
                H[0,0,0]+=k/2
                H[tuple(int(i==r) for r in range(3))]-=k
        if s==0:
            H+=U0
            for j,k in enumerate(t):
                if k<6:
                    for m,c in enumerate(coeff[k].coeffs()):
                        H[tuple(m*int(i==j) for i in range(3))]-=c/142
        return H
    F0={n:x+alpha[1]*comb(n,3) for n,x in G0.items()}
    if lo==2:F0[0]=F0[1]=Q(0)
    F1={n:(alpha[2]-alpha[1])*comb(n,3) for n in range(cap+1)}
    F2={n:x-alpha[2]*comb(n,3) for n,x in G2.items()}
    return [F0,F1,F2],eps,mod
def tangent(weights,F):
    from radial import charge
    b=[Q(i,10**8) for i in [105491917,774562500,1129765209]]
    c=[Q(i,10**14) for i in [-2052946757,-7491791,-5753273,-17495166,
        -1855249983,122622256,169478458,109909243,-320624356,166412820,
        6963495,-23306808,16681816,14346725]]
    for j in range(4):charge(j,c,sum(weights[j:]+b[j:],Q(0)))
    C=10**6*(theta-dot([a-b for a,b in zip(z,c)],As[0].inv())/2)
    mins=[min((f[n]-s*n,n) for n in r) for f,s,r in
          zip(F,b,(range(145),range(186),range(132,186)))]
    print('intercept',float(C),'separate minima',[(float(v),n) for v,n in mins])
    return C+sum(v for v,n in mins)
def run():
    from linear import intercept
    from radial import floors
    from verify import endpoint
    check_data()
    weights=floors()
    F,eps,mod=certificates()
    mid=tangent(weights,F)
    for s in range(3):check(s,eps,modifier=mod,degree=12,extended=True)
    uniform=Q(108,100000)
    for s in range(3):check(s,uniform,modifier=lambda s,t,A:A,extended=(s<2))
    C=intercept(200,weights)
    low=min(C-200*n+uniform*comb(n,3) for n in range(132))
    high=uniform*comb(186,3)
    print('low, middle, high',float(low),float(mid),float(high))
    assert min(low,mid,high)>1025
    assert endpoint(1025)<Q(316152116578308,10**15)
if __name__=='__main__':run()
