"""Numerical LP to fit common multipliers over sample supports."""
from optimize import *
from math import comb

def graph_trial(n):
    k=round(.0176*n-10.5)
    L=round(.080*n+5.33*k)
    depth=round(6.5+.00215*n)
    lower=round(27+.010*n)
    f,x=candidate(n,k,L,depth,3.54,lower,(3.5,4.4,5.5))
    return f,x

def problem(n,m=3,dmax=3):
    rate,x=graph_trial(n)
    data=modes(*x)
    n,k,s,d,cost,parts=data
    prec=ctx.prec
    comps=[w*w*A(dim) for r,dim,w in parts]
    costs=[A(dim)/d for r,dim,w in parts]
    cs=[A(r*(r+n-4))/(k*(k+n-4)) for r,dim,w in parts]
    cols=[];costvec=[]
    F0=d**2*cost
    M=2*max(i+j for j,b,i in x[-1])+2*m+3
    for v in range(dmax+1):
        ctx.prec=prec
        wts=[z**v for z in cs]
        f=expand(n,sum(p*z for p,z in zip(comps,wts))*poly([-s,1]))
        ctx.prec=130
        for j in range(m+1):
            t=mult(n,f)
            cols+= [f,t]
            costvec.extend([float(sum(a*z for a,z in zip(costs,wts)))]*2 if j==0 else [0.,0.])
            f=[a-b for a,b in zip(f+[A(0),A(0)],mult(n,t))]
    rows=[]
    for i in range(M):
        a=[t[i] if i<len(t) else A(0) for t in cols]
        scale=F0 if i==0 else max(abs(x) for x in a)
        rows.append([float(x/scale) for x in a])
    return np.array(rows),np.array(costvec)

def fit(sets,m=3,dmax=3,slack=.0005):
    def basis(xs):
        js=np.arange(m+1)[None,:]
        ts=np.array(xs)[:,None]
        return np.stack(((1-ts**2)**js,ts*(1-ts**2)**js),axis=2).reshape(len(ts),-1)
    knots=np.linspace(-1,1,7)
    j=2*m+1
    z=np.linspace(0,1,j+1)
    B=np.array([comb(j,h)*z**h*(1-z)**(j-h) for h in range(j+1)]).T
    G=np.vstack([np.linalg.solve(B,basis(a+(b-a)*z)) for a,b in zip(knots,knots[1:])])
    g=np.kron(np.vander(np.linspace(0,1,30),N=dmax+1,increasing=True),G)
    N=G.shape[1]*(dmax+1)
    P=np.vstack([mat[1:] for mat,c in sets]+[g])
    rhs=np.r_[np.full(len(P)-len(g),slack),np.full(len(g),.008)]
    k=np.stack([m[0] for m,c in sets])
    C=np.stack([c for m,c in sets])
    P=np.vstack((P,k))
    rhs=np.r_[rhs,np.ones(len(k))]
    res=linprog(C.mean(axis=0),A_ub=-P*1e4,b_ub=-rhs*1e4,bounds=(-3000,3000),method='highs',options={'threads':1,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    if not res.success: return None
    print('ratios',C@res.x/(k@res.x))
    print(res.x.reshape(dmax+1,-1).tolist(),flush=True)
    return res.x

if __name__=='__main__':
    samples=[]
    for n in map(int,sys.argv[1:]):
        print(n,flush=True)
        samples.append(problem(n))
    fit(samples)
    fit(samples[:len(samples)//2]);fit(samples[len(samples)//2:])
