"""Numerical proposal of nonnegative v and signed test w. See radial.md."""
from fast import *
from scipy.sparse import hstack,eye

def plus(n,k,m,i,j,h,d):
    vals=[2.*i+n-2,2.*j+n-4,2.*h+n-6]
    x=vals.pop(d)
    R=n-6
    w=(x+R)*(x+2-R)/(4*x*(x+2))
    for z in vals:
        w=w/((x-z)*(x+z)*(x+2-z)*(x+2+z))
    for z in (2.*k+n-3,2.*m+n-5):
        w=w*((x+1-z)*(x+1+z))**2
    return np.sqrt(w)

def auxiliary(args,data,s,a,batch=11,degree=1,debug=False):
    """Trial w from a shifted, oblique first-coordinate grid.

    Project the squared norm of (J-s)w and w onto cubic interpolants
    whose transverse profiles depend on the mass of v along each line.
    Accumulate the resulting normal equations one line at a time.
    """
    n,k,m,L,J,H,width,depth,Hmax=args[:9]
    c=(1-s)/(n-1)
    i,j,h=data["coords"]
    z=data["z"]
    lanes=sorted(set(zip(j.tolist(),h.tolist())))
    N=len(lanes)
    S=depth+round(n**(1/3)*batch)
    center=logdim(n,L,J,H)
    def face(j,h):
        u=float(L)
        for t in range(3):u+=(center-logdim(n,u,j,h))/log1p(n/u)
        return u
    def coeff(j,h):
        return [((j-J)/sqrt(J+1))**p*((h-H)/sqrt(H+1))**q
                for p in range(degree+1) for q in range(min(m,degree-p)+1)]
    r=len(coeff(J,H))
    size=r*(S+3)
    info={}
    delta=[(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
    stars={b for u,y in lanes for _,dj,dh in delta
           if m<=(b:=(u+dj,y+dh))[0]<=k and 0<=b[1]<=m}
    index={(u,y):b for b,(u,y) in enumerate(lanes)}
    ids=np.fromiter((index[t] for t in zip(j,h)),np.int64)
    norms=np.sqrt(np.bincount(ids,z*z))
    origin={}
    for u,y in stars:
        val=face(u,y)
        origin[u,y]=floor(val+1e-6)+1-depth
        if (u,y) in index:
            t=1-(val-floor(val+1e-6))
            g=np.array([-t*(t-1)*(t-2)/6,(t+1)*(t-1)*(t-2)/2,
                        -(t+1)*t*(t-2)/2,(t+1)*t*(t-1)/6])
            info[u,y]=np.outer(g,coeff(u,y)).ravel()*norms[index[u,y]]
    v=np.zeros((N,S))
    pos=i-np.array([origin[x] for x in lanes])[ids]
    v[ids,pos]=z
    Q=None
    rhs=np.zeros(size)
    for u,y in sorted(stars):
        start=origin[u,y]
        # Include first-coordinate ghost sites whenever a neighbor contributes.
        neighbors=[(di,u+dj,y+dh) for di,dj,dh in delta if (u+dj,y+dh) in index]
        start=min(origin[q,b]-di for di,q,b in neighbors)
        stop=max(origin[q,b]-di for di,q,b in neighbors)+S
        nn=stop-start
        I=[];Jc=[];W=[]
        for di,q,b in neighbors:
            xs=origin[q,b]-di
            ii=np.arange(xs,xs+S)
            if (di,q,b)==(0,u,y):
                edge=-s*np.ones(S)
            else:
                edge=plus(n,k,m,ii+min(0,di),min(u,q),min(y,b),
                          0 if di else 1 if u!=q else 2)
            I.append(np.arange(xs-start,xs-start+S))
            Jc.append(np.arange(S))
            W.append(edge/c)
        rows=np.concatenate(I)
        cols=np.concatenate(Jc)
        edges=np.concatenate(W)
        M=coo_matrix((edges,(rows,np.repeat(np.arange(len(neighbors)),S)*S+cols)),
                         shape=(nn,S*len(neighbors))).tocsr()
        base=(np.arange(S)[:,None]*r+np.arange(4*r)).ravel()
        mat=np.array([info[q,b] for di,q,b in neighbors])
        P=coo_matrix((np.repeat(mat,S,0).ravel(),
                      (np.repeat(np.arange(S*len(neighbors)),4*r),np.tile(base,len(neighbors)))),
                     shape=(S*len(neighbors),size)).tocsr()
        T=M@P
        B=T.T@T
        if (u,y) in index:
            q=P[:S,:] # (0,0,0) is first in delta
            rhs+=q.T@v[index[u,y]]
            B=B+a*a*(q.T@q)
        Q=B if Q is None else Q+B
    x=spsolve(Q.tocsc()+1e-10*eye(size,format='csc'),rhs)
    if debug:print("projection",N,S,r,(rhs@x)*(1-s*s)**2,flush=True)
    # No extra temporary matrix with one row per supported site.
    out=np.zeros((N,S))
    mat=np.array([info[q] for q in lanes])
    for off in range(4*r):
        out+=mat[:,off,None]*x[off:off+S*r:r][None,:]
    return out,[(origin[q],*q) for q in lanes]

def propose(args,a,batch,degree,debug=False):
    n,k,m=args[:3]
    start=clock()
    f,data=trial(*args)
    coords=data["coords"]
    z=data["z"]
    A=matrix(n,k,m,coords)
    s=min(data['s'],float(np.min((A@z)/z)))-1e-9
    p=round(s*10**13)
    if debug:print("trial",f,len(z),data['s'],s,clock()-start,flush=True)
    from fit import fit
    b=fit(n,k,m,coords,z,s,300,debug)
    out,lanes=auxiliary(args,data,s,a,batch,degree,debug)
    factor=2.**59/z.max()
    v={tuple(c):u for c,u in zip(coords.T.tolist(),np.rint(z*factor).astype("int64").tolist())}
    assert min(v.values())>0
    b={c:round(t) for c,t in zip(v,(b*factor).tolist())}
    out=np.rint(out*(2.**55/np.abs(out).max())).astype("int64")
    w={(i+t,j,h):u for (i,j,h),row in zip(lanes,out) for t,u in enumerate(row.tolist()) if u}
    if debug:print("proposal",len(v),len(w),clock()-start,flush=True)
    return p,v,w,b

if __name__=="__main__":
    from scan import arglist
    for n,m in [(4096,0),(16384,2),(32768,16)]:
        args=arglist(n,.18 if not m else (.205 if n<30000 else .25),m,mode=0)
        args[-1]=.9 if n<30000 else .955
        args[9]=400
        propose(args,round(.4*n**(1/3)),12,1,True)
