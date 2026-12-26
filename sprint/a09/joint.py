"""Joint fit of all three columns of the shell harmonic blocks.

The LP objective models the cost of increasing Q(1) and the benefit at the
long end of the radial constraints. All proofs use exact rational blocks.
"""
from angular import *
from replay import kernel
from extend import profile

def triangle_rows(n,d,X,Y,j,grid,m):
    b=X[j]; R=X[-1]
    def phi(v): return np.interp(v-1,X,Y)
    def G(x): return geg(n,d,x)
    t=np.linspace(0,1,grid)
    y=np.unique(np.r_[R*t,X,(R-b)*t,b+(R-b)*t,b-(R-b)*t,R*(1-t*t)])
    y=y[(y>=0)&(y<=R)]
    i,h=np.triu_indices(len(y))
    U=1+y[i]; W=1+y[h]
    # Two equal long sides can become active between the regular grid knots.
    axis=np.linspace(1,1+R,601)
    U=np.r_[U,axis,axis,axis]
    W=np.r_[W,axis,axis+1e-5,axis+3e-4]
    for case in (0,1,2):
        T=np.maximum(1,(1+b)/(W if case==1 else U))
        if case==0: T=T*0+1
        take=(T*W<1+(R if case else b)+1e-8)&((T*U if case==1 else T)<1+b+1e-8)
        u,w,v=U[take],W[take],T[take]
        A=G((u+1-w)/(2*np.sqrt(u)))
        B=G((w+1-u)/(2*np.sqrt(w)))*np.exp(phi(v*u)-phi(v*w))[:,None]
        C=G((w+u-1)/(2*np.sqrt(u*w)))*np.exp(phi(v)-phi(v*w))[:,None]
        if case==0:
            yield np.c_[(1-.0004)*A+B+C,A*0,A*0]
        elif case==1:
            for z in [B,B+C]:
                yield np.c_[(1-m)*A,z,A*0]
        else:
            yield np.c_[A*0,(1-m)*A+B,C]
            yield np.c_[A*0,(1-m)*A+B,C*0]

def fit_joint(n,j,c0,X,Y,extra=3,m=.025,grid=25,benefit=.0018,diag=None,debug=False):
    d=len(c0)-1+extra; c=np.pad(c0,(0,extra)); b=X[j]; R=X[-1]
    hi=1-0.5*(1+b)/(1+R)
    sc=np.maximum.accumulate(c)
    scale=np.r_[sc*.02,sc,sc]
    offset=np.r_[c,0*c,0*c]
    eye=np.eye(d+1)
    diag=diag or np.exp(-Y[j])*.2
    obj=np.r_[np.ones_like(c)/sum(c),-benefit*eye[0],np.full_like(c,benefit*diag/sum(c))]*scale*1e4
    def pack(a,b):
        aa=a*scale
        bb=np.broadcast_to(b,(len(a),))-a@offset
        den=np.maximum.reduce([np.max(abs(aa),axis=1),abs(bb),np.full(len(a),1e-8)])
        return aa/den[:,None],bb/den
    A,rhs=(np.concatenate(seq) for seq in zip(*(pack(a,-1e-7) for a in triangle_rows(n,d,X,Y,j,grid,m))))
    bounds=[(0,0)]+[(-u/(.02*v)+1e-5,20) for u,v in zip(c[1:],sc[1:])]+[(-120,120)]*(d+1)+[(0,1e5)]*(d+1)
    AA=[]; bb=[]
    def add(a,b):
        ac,bc=pack(a,b)
        AA.append(ac); bb.append(bc)
    def psd(t,i):
        add(np.c_[-.998*t[:,None]**2*eye[i],2*t[:,None]*eye[i],-eye[i]],0)
    for t in np.geomspace(.05,1e5,34):
        for u in (-t,t):
            psd(np.full(d+1,u),np.arange(d+1))
    eps=[2e-6,1e-4,2e-4]
    def neg(x,k):
        G=geg(n,d,x)
        a=np.hstack([G*(i==k) for i in range(3)])
        add(a,-eps[k]-5e-10*np.max(abs(a)*scale,axis=1))
    for k,H in enumerate([.5,.5,hi]):
        neg(np.linspace(-1,H,231),k)
    active=np.unique(np.linspace(0,len(A)-1,250,dtype=int))
    for it in range(43):
        res=linprog(obj,A_ub=np.vstack([*AA,A[active]]),b_ub=np.concatenate([*bb,rhs[active]]),
                    bounds=bounds,method="highs-ds",options={"primal_feasibility_tolerance":1e-10,"dual_feasibility_tolerance":1e-10})
        if not res.success: raise ValueError(res.message)
        C,l,v=np.split(res.x*scale+offset,3)
        err=A@res.x-rhs
        pending=False
        if err.max()>2e-10:
            pending=True
            ix=np.flatnonzero(err>1e-10)
            take=ix[np.argsort(err[ix])[-70:]]
            active=np.unique(np.r_[active,take])
        mask=np.flatnonzero((l*l>C*v*.9995)&(C>0))
        if len(mask):
            pending=True
            psd(l[mask]/C[mask],mask)
        worst=[]
        for k,(coeff,H) in enumerate([(C,.5),(l,.5),(v,hi)]):
            x,y=maxima(n,coeff,H)
            worst.append(np.max(y))
            if np.max(y)>-eps[k]*.1:
                pending=True
                neg(x[y>-eps[k]*.5],k)
        if debug: print(it,len(active),round(l[0],6), round(sum(v)/sum(C),3),round((sum(C)/sum(c)-1)*1e6,3), np.round(worst,7),err.max(),len(mask),mask,np.round((l*l/(C*v))[mask],5),flush=True)
        if not pending:
            return C,l,v
    raise ValueError("unresolved angular constraints")

def joint(n,j=29,length=0,slope=1,**kwargs):
    r=dict(n=n,split=j)
    if length: r.update(profile(n,j,length,slope))
    X,Y,c=[np.array(list(map(float,v))) for v in kernel(r)]
    C,l,v=fit_joint(n,j,c,X,Y,**kwargs)
    r.update(gegenbauer=[str(F(i)) for i in C],between=[str(F(i)) for i in l],long=[str(F(i)) for i in v])
    return r

if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        for j in (29,):
            t=time.time()
            try:
                r=joint(n,j,debug=True)
                X,Y,c=kernel(r)
                print(n,j,'l0',float(F(r['between'][0])),'b',sum(floats(r['long']))/float(sum(c)),'sec',time.time()-t,flush=True)
                ctx.prec=192
                P=ref.base.angular(n,c)
                print(n,j,'boxes',ref.independent(n,c,P,X,Y,j,r)[0],'sec',time.time()-t,flush=True)
                print(n,j,'inner',ref.base.triangles(P,X[:j+1],Y[:j+1]),'sec',time.time()-t,flush=True)
            except Exception as e: print(n,j,repr(e),flush=True)
