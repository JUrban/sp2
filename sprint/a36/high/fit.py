"""Non-rigorous search using the scalar transform at selected contractions."""
from contract import *
from common import fit,graph_trial,mult,np

def problem(n,ds,slope,m=3,dmax=3):
    rate,x=graph_trial(n)
    data=modes(*x)
    n,k,s,d,cost,parts=data
    prec=ctx.prec
    comps=[w*w*A(dim) for r,dim,w in parts]
    cs=[A(r*(r+n-4))/(k*(k+n-4)) for r,dim,w in parts]
    orig=[sum(p*z**i for p,z in zip(comps,cs))*poly([-s,1]) for i in range(dmax+1)]
    M=max(w.degree() for w in orig)+2*m+2
    for delta in ds:
        cols=[];costvec=[]
        N=n-delta
        ctx.prec=prec
        lam=(-A(str(slope))*delta/n).exp()
        vals=[w(lam) for w in orig]
        for j,w in enumerate(orig):
            ctx.prec=prec
            f=expand(N,w(poly([0,lam])))
            ctx.prec=130
            for i in range(m+1):
                t=[c*lam for c in mult(N,f)]
                cols+=[f,t]
                c=vals[j]/vals[0]*(1-lam*lam)**i
                costvec.extend([float(c),float(c*lam)])
                f=[a-b*lam for a,b in zip(f+[A(0),A(0)],mult(N,t))]
        rows=[]
        for i in range(M):
            a=[t[i] if i<len(t) else A(0) for t in cols]
            scale=a[0] if i==0 else max(abs(x) for x in a)
            rows.append([float(x/scale) for x in a])
        yield np.array(rows),np.array(costvec)

if __name__=='__main__':
    samples=[]
    for n in map(int,sys.argv[1:]):
        print(n,flush=True)
        for x in problem(n,[0,124],.342):
            samples.append(x)
            print('Set',len(samples),flush=True)
        fit(samples,slack=.004)
        fit(samples,slack=.001)
