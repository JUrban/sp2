"""Explore multiplier polynomials. Validate every answer by direct expansion."""
from modal import *
from sweep import candidate,loadtable
from scipy.optimize import linprog,OptimizeWarning
import numpy as np
from time import perf_counter
import warnings
from math import comb
warnings.filterwarnings('ignore', category=OptimizeWarning, message='Unrecognized options detected.*')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'a06'))
from angles import mult

def lp(data,m=2,epsilon=1e-7,slack=1e-5):
    n,k,s,d,cost,parts=data
    cols=[];costs=[]
    F0=d**2*cost
    prec=ctx.prec
    for r,dim,w in parts:
        ctx.prec=prec
        f=expand(n,w*w*A(dim)*poly([-s,1]))
        ctx.prec=120
        for j in range(m+1):
            t=mult(n,f)
            cols+= [f,t]
            costs.extend([float(A(dim)/d)]*2 if j==0 else [0.,0.])
            f=[a-b for a,b in zip(f+[A(0),A(0)],mult(n,t))]
    M=max(len(t) for t in cols)
    rows=[]
    for i in range(M):
        a=[t[i] if i<len(t) else A(0) for t in cols]
        scale=F0 if i==0 else max(abs(x) for x in a)
        rows.append([float(x/scale) for x in a])
    mat=np.array(rows)
    def basis(xs):
        js=np.arange(m+1)[None,:]
        ts=np.array(xs)[:,None]
        return np.stack(((1-ts**2)**js,ts*(1-ts**2)**js),axis=2).reshape(len(ts),-1)
    # Force positive Bernstein coefficients on six subintervals.
    knots=np.linspace(-1,1,7)
    j=2*m+1
    z=np.linspace(0,1,j+1)
    B=np.array([comb(j,h)*z**h*(1-z)**(j-h) for h in range(j+1)]).T
    G=np.vstack([np.linalg.solve(B,basis(a+(b-a)*z)) for a,b in zip(knots,knots[1:])])
    g=np.kron(np.eye(k+1),G)
    for it in range(30):
        P=np.vstack((mat[1:],g))
        rhs=np.r_[np.full(len(mat)-1,epsilon),np.full(len(g),slack)]
        res=linprog(costs,A_eq=mat[:1]*1e4,b_eq=[1e4],A_ub=-P*1e4,b_ub=-rhs*1e4,bounds=(-3000,3000),method='highs',options={'threads':1,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not res.success: return None
        multipliers=[]
        cuts=[]
        for i,col in enumerate(res.x.reshape(k+1,-1)):
            q=poly([])
            for j in range(m,-1,-1):
                q=q*poly([1,0,-1])+poly([A(f'{v:.16e}') for v in col[2*j:2*j+2]])
            coeffs=[c.str(28,radius=False) for c in q.coeffs()]
            multipliers.append(coeffs)
            u=poly([A(c) for c in coeffs])
            if not positive(u):
                roots=np.polynomial.polynomial.polyroots([float(c) for c in u.derivative().coeffs()])
                for z in roots:
                    if abs(z.imag)<1e-7 and -1<z.real<1 and float(u(A(float(z.real))))<slack*.9:
                        cuts.append(np.kron(np.eye(k+1)[i],basis([z.real])))
        if not cuts:
            ctx.prec=prec
            return multipliers
        g=np.vstack((g,*cuts))
    return None

def trial(n,k,L,m=2,profile=False):
    rate,x=candidate(n,k,L,min(12,k),3.54,round(25+.01*n))
    if x is None: return None
    data=modes(*x)
    start=perf_counter()
    co=lp(data,m)
    if co is None: return None
    val=proof(data,co,profile)
    return form(*x,co,out(val))

if __name__=='__main__':
    B=loadtable()
    for target in sys.argv[1:]:
        n,k,L,m=map(int,target.split(','))
        start=perf_counter()
        row=trial(n,k,L,m,True)
        print(n,k,L,m,'log vs a06',float(A(row[-1]).log())-B[n] if row else None,perf_counter()-start,flush=True)
