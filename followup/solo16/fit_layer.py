"""Small second-order cone search for a harmonic interaction with a new layer."""
from extension import setup,basis
from pricing import HERE,load,dyad,Q
from check_mid import harmonics,positive,approx
from scipy.special import eval_gegenbauer
from scipy.optimize import minimize_scalar
import numpy as np
import cvxpy as cp
from pathlib import Path
import json

def maxima(deg,coef,c):
    grid=np.linspace(-1,c,4001)
    y=basis(deg,grid)@coef
    ix=np.flatnonzero((y[1:-1]>=y[2:])&(y[1:-1]>=y[:-2]))+1
    peaks=[-1.,c]
    for j in ix:
        ff=lambda t: -basis(deg,np.array([t]))[0]@coef
        res=minimize_scalar(ff,method='bounded',bounds=grid[j-1:j+2:2],options={'xatol':1e-13})
        peaks.append(res.x)
    peaks=np.array(peaks)
    return peaks,basis(deg,peaks)@coef

def triangle_rows(case,B,ind,w,n):
    p,f,t,k=[case[key] for key in ('p','f','t','k')]
    grid=1+(t-1)*(.5-.5*np.cos(np.linspace(0,np.pi,n)))
    i,j=np.triu_indices(len(grid))
    r,s=grid[i],grid[j]
    y=(r+B-s)/(2*np.sqrt(r*B))
    z=(s+B-r)/(2*np.sqrt(s*B))
    u=z>w
    r,s,y,z=r[u],s[u],y[u],z[u]
    x=(r[:,None]+s[:,None]-np.linspace(t,B,13))/(2*np.sqrt(r*s))[:,None]
    a=(-p(x)+(1-.5*r**-k-.5*s**-k)[:,None]*f(x)).min(axis=1)
    assert a.min()>0
    H=basis(ind,y)*(s**k)[:,None]
    K=basis(ind,z)*(r**k)[:,None]
    yhigh=y>w
    G=np.vstack([K,(H+K)[yhigh]])
    A=np.r_[a,a[yhigh]]
    return G/A[:,None]

def propose(case,B,deg=22,show=False,buffer=.992,mesh=0):
    p,f,t,N,k,M,a=[case[key] for key in ('p','f','t','N','k','M','a')]
    B=float(B)
    assert t<B<1.53
    a=np.r_[a,np.zeros(max(deg-len(a)+1,0))][:deg+1]
    ind=np.flatnonzero(a>1e-8)
    si=np.arange(deg+1)
    R=.5*np.sqrt(B/t)+5.e-9
    E=1-.5/B+5.e-9
    u=np.linspace(-1,R,170)
    v=np.linspace(-1,E,151)
    # The contact corner is generally the active mixed triangle.
    # The verifier checks the entire three-dimensional family.
    Y=np.array([.5*np.sqrt(B)])
    q=-p(1-B*.5)
    assert q>0
    if mesh:
        trig=triangle_rows(case,B,ind,R,mesh)
        tri_active=np.unique(np.r_[0,np.arange(0,len(trig),10),len(trig)-1])
    hv=cp.Variable(len(ind))
    m=cp.Variable(deg+1)
    a0=2.e-4  # units of 1/1000 for the mixed polynomial
    b0=2.e-8
    for it in range(13):
        G=basis(ind,u)
        V=basis(si,v)
        cons=[2*basis(ind,Y)@hv<=1000*q*buffer, G@hv<=-a0,
              V@m<=-b0, m>=0, cp.square(hv*.001/np.sqrt(a[ind]))<=m[ind]]
        if mesh:cons.append(trig[tri_active]@hv<=1000*buffer)
        objective=2*M*.001*hv[0]-cp.sum(m)
        prob=cp.Problem(cp.Maximize(objective),cons)
        prob.solve(solver='CLARABEL',tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-10,max_iter=150)
        assert hv.value is not None,prob.status
        l,r=maxima(ind,hv.value,R)
        j,s=maxima(si,m.value,E)
        if show:print('step',it,prob.status,round(prob.value,7),r.max(),s.max(),flush=True)
        if mesh:
            outside=np.flatnonzero(trig@hv.value>1000*buffer+.02)
            tri_active=np.unique(np.r_[tri_active,outside])
        if max(r)<-.45*a0 and it>=4 and (not mesh or len(outside)==0):break
        u=np.r_[u,l[r>-.65*a0]]
        v=np.r_[v,j[s>-.5*b0]]
    else: raise ValueError('discrete signs')
    h=np.zeros(deg+1)
    h[ind]=hv.value*.001
    from scipy.optimize import linprog
    lower=np.zeros(deg+1)
    lower[ind]=h[ind]**2/a[ind]
    for _ in range(20):
        V=basis(si,v)
        lp=linprog(np.ones(len(si)), A_ub=V, b_ub=np.full(len(V),-2e-8),
                   bounds=[(x,None) for x in lower],method="highs",
                   options={"primal_feasibility_tolerance":1e-10,"dual_feasibility_tolerance":1e-10})
        if not lp.success:raise RuntimeError(lp.message)
        j,s=maxima(si,lp.x,E)
        if max(s)<-3.e-9:break
        v=np.r_[v,j[s>-1.e-8]]
    else: raise ValueError("outer sign")
    h=list(map(dyad,h))
    A=list(map(dyad,a))
    bs=[dyad(max(float(x),0.))+Q(1,10**11) for x in lp.x]
    for i in ind:
        bs[i]=max(bs[i],h[i]**2/A[i]+Q(1,10**12))
    h=[q*Q(999999,10**6) for q in h]
    value=2*M*approx(h[0])-sum(approx(t) for t in bs)
    print('Layer T %.8f B %.8f extension %.9f eta %.8f m %.7f'%(t,B,value,approx(h[0]),sum(map(approx,bs))),flush=True)
    return dict(B=str(dyad(B)),mixed=list(map(str,h)),outer=list(map(str,bs)))

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    parser.add_argument("--file",type=Path,default=HERE/'four.json')
    parser.add_argument("--index",type=int,required=True)
    parser.add_argument("--degree",type=int,default=22)
    parser.add_argument("--buffer",type=float,default=.992)
    parser.add_argument("--mesh",type=int,default=0)
    parser.add_argument("--show",action='store_true')
    parser.add_argument("upper",type=float,nargs='+')
    args=parser.parse_args()
    w=load(args.file)
    row=w['caps'][args.index]
    case=setup(row)
    result=[]
    for b in args.upper:
        try:
            layer=propose(case,b,deg=args.degree,show=args.show,buffer=args.buffer,mesh=args.mesh)
            result.append(dict(row,layer=layer))
            args.out.write_text(json.dumps(dict(caps=result),separators=(',',':'))+'\n')
        except Exception as e:
            print("failed",b,type(e).__name__,e,flush=True)
