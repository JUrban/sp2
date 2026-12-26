"""Finite bridge via a positive residual and a two-dimensional radial estimate."""
from endpoint import graph_rows,R
from fast import setup

def propose(n,root,edges,shift):
    # Numerical proposal only. The proof uses only the integer v.
    import numpy as np
    from scipy.sparse import coo_matrix,eye
    from scipy.sparse.linalg import eigsh,spsolve
    mat=coo_matrix((np.array(list(edges.values()))*2.**-60,np.array(list(edges)).T),
                   shape=(len(root),)*2).tocsc()
    mat=mat+mat.T
    sigma=.62537+(28050-n)*.00000722
    lam=eigsh(mat,k=1,sigma=sigma,v0=np.ones(len(root)),tol=1e-12)[0][0]
    s=lam-shift*(1-lam)/n
    # Two rightmost points per j row, ordered as in graph_rows.
    # This list is a rounded numerical fit of the radial objective at n=27950.
    fit=[9,195,0,375,27,813,304,1618,0,1019,188,2384,1218,4502,19,3272,
         1392,5980,0,4010,1504,7439,0,4623,1537,8698,0,5048,1491,9591,
         0,5232,1379,10000,0,5164,1225,9886,0,4864,1053,9287,0,4387,
         886,8308,0,3796,735,7092,0,3161,606,5787,0,2539,500,4522,0,1973,
         415,3388,0,1490,349,2438,0,1101,300,1687,0,807,271,1125,49,561,
         0,272]
    rhs=np.zeros(len(root))
    rhs[[i>=hi-1 for _,lo,hi in graph_rows() for i in range(lo,hi+1)]]=fit
    u=spsolve(mat-s*eye(len(root)),rhs)
    u*=2.**140/max(abs(u))
    return [max(0,round(float(z))) for z in u]

def check(n,shift=1.9,verbose=False):
    k=563
    root,edges=setup(n,k,list(graph_rows()))
    v=propose(n,root,edges,shift)
    assert len(v)==len(root) and all(type(z)==int and z>=0 for z in v)
    jv=[0]*len(v)
    for (i,j),w in edges.items():
        jv[i]+=w*v[j]
        jv[j]+=w*v[i]
    norm=sum(z*z for z in v)
    assert norm>0
    s=R(min((x<<40)//z for x,z in zip(jv,v) if z))/(1<<100)
    lam=R(sum(x*z for x,z in zip(jv,v)))/(norm<<60)
    assert 0<s<lam<1
    M=sum(x*z for x,z in zip(root,v))
    rank=R.bin_uiui(n+k-4,k)*(2*k+n-3)/(n-3)
    P=M**2/(norm*rank)
    t=n*(lam-s)/(2*(1-s))
    m=R(n)/2
    beta=(m+1)*m.sqrt()*(m+R(1)/2).gamma()*(R(3)/2).gamma()/(m+2).gamma()
    rho=(1+t+((1-t)**2+4*beta**2*t).sqrt())/2-(m+1)*s**m
    assert rho>0
    score=(P*(m+1)/rho).log()+m*((1-s)/2).log()+n*R(3)/5*R(2).log()
    if verbose:print(n,shift,float(s),float(lam),float(t),float(beta),float(rho),float(score))
    return score
if __name__=='__main__':
    scores=[]
    for n in range(27936,28050):
        z=check(n)
        assert z<R('-0.0004')-R('0.0018')*(n-27936), (n,z)
        scores.append((z.upper(),n))
    print(len(scores),'dimensions, worst log bound and dimension',max(scores))
