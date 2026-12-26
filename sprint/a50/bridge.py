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
    sigma=.62456+(28050-n)*.00000722
    lam=eigsh(mat,k=1,sigma=sigma,v0=np.ones(len(root)),tol=1e-12)[0][0]
    s=lam-shift*(1-lam)/n
    # Two rightmost points per j row, ordered as in graph_rows.
    # This list is a rounded numerical fit of the radial objective at n=27950.
    fit=[9,225,0,428,21,926,327,1829,0,1115,172,2643,1291,4952,0,3525,
         1431,6454,0,4209,1504,7876,0,4760,1501,9036,0,5104,1429,9775,
         0,5201,1303,10000,0,5050,1147,9699,0,4684,983,8939,0,4161,
         827,7846,0,3548,688,6571,0,2911,568,5260,0,2303,467,4032,
         0,1761,383,2963,0,1306,314,2092,0,946,262,1420,0,678,228,929,
         42,458,0,220]
    rhs=np.zeros(len(root))
    rhs[[i>=hi-1 for _,lo,hi in graph_rows() for i in range(lo,hi+1)]]=fit
    u=spsolve(mat-s*eye(len(root)),rhs)
    u*=2.**140/max(abs(u))
    return [max(0,round(float(z))) for z in u]

def check(n,shift=1.9,verbose=False):
    k=555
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
    for n in range(27940,28050):
        z=check(n)
        assert z<R('-0.0012'), (n,z)
        scores.append((z.upper(),n))
    print(len(scores),'dimensions, worst log bound and dimension',max(scores))
