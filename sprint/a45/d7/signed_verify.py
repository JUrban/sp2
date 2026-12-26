"""Signed angular and radial certificate for the seven-dimensional local bound."""
if not __debug__:raise RuntimeError("Assertions required")
from auxiliary import *
def signed_data():
    file="signed.json"
    lo,hi,tol=132,170,25
    blocks,g,mu,m=unpack(file)
    assert m==136 and len(blocks)==7 and len(g)==12
    d=12
    ch=cheby(6)
    for j,M in enumerate(blocks):
        if j==0:
            positive_definite(M)
            continue
        n=M.nrows()
        T=Mat([[f[i] for i in range(n)] for f in ch[:n]])*Mat([[f[i] for i in range(n)] for f in L[:n]]).inv()
        positive_definite(Bs[2][j]*10**6+T.transpose()*M*T)
    W,a,c=polynomial(blocks,g,d)
    f=a-sum(u*h for u,h in zip(g,G[1:]))
    coeffs=[]
    t=f
    for i in range(12,-1,-1):
        alpha=t[i]/G[i][i]
        coeffs.insert(0,alpha)
        t-=alpha*G[i]
    assert not t
    v=[int(i in (0,4,8)) for i in range(14)]
    def gain(n):
        J=Q(n-2,m-2)
        h=[(J-1)*u+J*x for u,x in zip(coeffs[1:],g)]
        if n in (lo,hi):
            for l,r in enumerate(h,1):
                positive_definite(As[l]*10**6+col(v)*col(v).transpose()*r)
        return comb(n,3)*tau-n*(f(1)/6+sum(h)/2)+comb(n,2)*(J-1)*coeffs[0]
    tau=mu-Q(tol,10**6)
    gains={k:gain(k) for k in range(lo,hi+1)}
    print('signed',float(mu),float(c),float(coeffs[0]),flush=True)
    print([(n,float(gains[n])) for n in [lo,m,140,150,hi]],flush=True)
    U=combine(W,a/(m-2))
    def modifier(s,t,A):
        X=add(U,A)
        k=10**6*((414-hi)*prices[2]+((220-hi)*prices[1] if s<2 else 0))/(hi-2)
        for i,j in enumerate(t):
            if j==7:
                X[0,0,0]+=k/2
                X[tuple(int(i==r) for r in range(3))]-=k
        return X
    return gains,tau,modifier

def run():
    from linear import intercept
    from radial import floors
    from verify import endpoint
    check_data()
    weights=floors()
    low=intercept(200,weights)-200*131
    line=intercept(20,weights)
    gains,tau,mod=signed_data()
    mid=min(line-20*n+gains[n] for n in range(132,171))
    for s in range(3):check(s,tau,modifier=mod,degree=12)
    # The unmodified triple margin for large I_2.
    for s in range(3):check(s,Q(1,1000),modifier=lambda s,t,A:A)
    high=Q(comb(171,3),1000)
    print('low, middle, high',float(low),float(mid),float(high))
    assert min(low,mid,high)>750
    assert endpoint(750)<Q(316157922675969,10**15)
if __name__=='__main__':run()
