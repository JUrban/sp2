"""Numerical derivative approximation on the angular support."""
from fast import *
from scipy.sparse import eye
prepare_fit=ct.CDLL(str((here/'relax.so').resolve())).prepare_fit
i,p,q=ct.c_int,ndpointer(np.int32,1,flags="C_CONTIGUOUS"),ndpointer(np.float64,1,flags="C_CONTIGUOUS")
prepare_fit.argtypes=[i,i,p,p,q,q,q,q,ct.c_double,ct.c_double,i]
def outer(n,k,m,coords):
    i,j,h=coords
    index=i+n*(j+n*h)
    code=np.unique(np.concatenate([index,index+1,index[i>k]-1,
                        index[j<k]+n,index[j>m]-n,index[h<m]+n*n,index[h>0]-n*n]))
    return np.array([code%n,code//n%n,code//(n*n)]),np.searchsorted(code,index)

def fit(n,k,m,coords,z,s,iterations,debug=False):
    st=clock()
    ext,index=outer(n,k,m,coords)
    ii,jj,hh=ext
    B=matrix(n,k,m,ext)
    C=ii*(ii+n-2)+jj*(jj+n-4)+hh*(hh+n-6)
    y=np.zeros(len(ii));y[index]=z
    F=.5*(B@(C*y)-(C+2)*(B@y))
    R=(B-s*eye(len(ii)))[:,index].tocsr()
    del B
    R.sort_indices()
    r=R.T@F
    up=np.zeros_like(z)
    nxt=(np.diff(coords[0])==1)&(np.diff(coords[1])==0)&(np.diff(coords[2])==0)
    line=R[index,:].diagonal(1)
    up[:-1]=np.where(nxt,line,0)
    c=(1-s)/(n-1)
    b=np.zeros_like(z)
    status=prepare_fit(len(z),len(ii),R.indptr,R.indices,R.data,up,r,b,
                       max(s+.00008,2*up.max()+.00001),(3*c)**2,iterations)
    assert status==0
    if debug:
        e=F-R@b
        print("fit",iterations,len(z),len(ii),np.linalg.norm(e)/np.linalg.norm(F),
              c*np.linalg.norm(b)/np.linalg.norm(F),clock()-st,flush=True)
    return b
if __name__=="__main__":
    from scan import arglist
    for n,m in [(4096,0),(16384,2),(32768,16),(65536,52)]:
        args=arglist(n,.18 if not m else (.205 if n<30000 else .25),m,mode=0)
        args[-1]=.9 if n<30000 else .955
        args[9]=400
        _,data=trial(*args)
        for t in (50,120,240):
            fit(*args[:3],data["coords"],data["z"],data["s"],t,True)
