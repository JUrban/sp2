from triples import *
def cheby(d):
    v=[L[0],X]
    for j in range(1,d):v.append(2*X*v[-1]-v[-2])
    return v
def unpack(file):
    obj=json.loads((here/file).read_bytes())
    scale=obj['scale']*1000
    blocks=[mq(m)/scale for m in obj['blocks']]
    g=[Q(u,scale) for u in obj['g']]
    mu=Q(obj['mu'],scale)
    return blocks,g,mu,obj['n']
def polynomial(blocks,g,d):
    v=cheby(len(blocks)-1)
    assert all(m.nrows()==len(v)-i for i,m in enumerate(blocks))
    A=tensor([blocks],v,v,d)
    W=(A+A.transpose(2,0,1)+A.transpose(1,2,0))*Q(1,3)
    a=sum(W[i,j,k]*X**(j+k) for i,j,k in product(range(d+1),repeat=3))
    c=a(1)/6+sum(g)/2
    assert len(g)<len(G)
    a+=sum(u*f for u,f in zip(g,G[1:]))
    assert a.degree()<=d
    return W,a,c
def combine(W,a):
    U=W.copy()
    for i,x in enumerate(a.coeffs()):
        U[i,0,0]+=x
        U[0,i,0]+=x
        U[0,0,i]+=x
    return U
def add(U,V):
    x=U.copy()
    n=len(V)
    assert n<=len(U)
    x[:n,:n,:n]+=V
    return x
