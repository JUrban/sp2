"""Numerical pilot of a harmonic extension of a cap to a second shell.

Mixed coefficients h_j and outer coefficients m_j satisfy h_j^2<=a_j m_j.
The constant coefficient is treated as one of the harmonics.
"""
import numpy as np
from scipy.special import eval_gegenbauer
import cvxpy as cp
from midpoint import cheb
from check_mid import HERE,Q,approx,cap_data,vector_data,source
from pricing import load
import argparse

def basis(deg,x):
    return eval_gegenbauer(deg,7,x[:,None])/eval_gegenbauer(deg,7,1.)

def setup(row):
    info=row if 'cap' in row else source()['weighted'][row['source']]
    k,lam=info['power'],Q(info['self_shift'])
    a=list(map(Q,row['a']))
    p,f,c,t,N,A=cap_data(info['cap'],k,lam,Q(row['scale']),a)
    p,f,c,t,N,A,J=vector_data(row,info['cap'],Q(row['scale']),a,p,f,c,t,N,A)
    return dict(p=cheb(p),f=cheb(f),t=approx(t),N=approx(N),k=k,M=approx(Q(row.get('M',str(N)))),
                a=np.array([1.]+list(map(approx,a))))

def fit(case,B,order=15,deg=22,show=False,extra=0.,mix=0.,out_slack=0.):
    p,f,t,N,k,M,a=[case[key] for key in ('p','f','t','N','k','M','a')]
    assert t<B<=1.53
    a=np.r_[a,np.zeros(max(deg-len(a)+1,0))][:deg+1]
    a[1:]+=extra
    ind=np.flatnonzero(a>1e-8)
    u=1+(t-1)*np.linspace(0,1,order)
    i,j=np.triu_indices(len(u))
    r,s,b=np.broadcast_arrays(u[i,None],u[j,None],np.linspace(t,B,order//2+2))
    r,s,b=r.ravel(),s.ravel(),b.ravel()
    x=(r+s-b)/(2*np.sqrt(r*s))
    y=(r+b-s)/(2*np.sqrt(r*b))
    z=(s+b-r)/(2*np.sqrt(s*b))
    A=s[:,None]**k*basis(ind,y)+r[:,None]**k*basis(ind,z)
    q=-p(x)+(1-.5*r**-k-.5*s**-k)*f(x)
    si=np.arange(deg+1)
    # H outputs R in units of .001, E is in natural units.
    hv=cp.Variable(len(ind))
    m=cp.Variable(deg+1)
    c=1-.5/B
    w=.5*np.sqrt(B/t)
    G=basis(ind,np.linspace(-1,w,631))
    V=basis(si,np.linspace(-1,c,621))
    cons=[A@hv<=1000*q, G@hv<=mix, V@m<=out_slack, m>=0, cp.square(hv*.001/np.sqrt(a[ind]))<=m[ind]]
    objective=2*M*.001*hv[0]-cp.sum(m)
    prob=cp.Problem(cp.Maximize(objective),cons)
    prob.solve(solver='CLARABEL',tol_gap_abs=1e-8,tol_feas=1e-9,max_iter=120)
    if hv.value is None:
        print('error',t,B,prob.status)
        return
    h=hv.value*.001
    v=prob.value
    print('T %.6f B %.6f extension %.8g h0 %.8g m %.6g vn %.8g'%(t,B,v,h[0],sum(m.value),v/N),prob.status,flush=True)
    if show:
        print('h',ind,h.round(5))
        print('m',m.value.round(6))
        print('mixed hits',[(round(x,4),round(y,4)) for x,y in zip(np.linspace(-1,w,631),G@hv.value) if y>mix-1.e-4][:20])
        active=np.argsort(1000*q-A@hv.value)[:10]
        print('tri hits',np.c_[r[active],s[active],b[active],(1000*q-A@hv.value)[active]].round(6))
    return v,h,m.value

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--witness',default=HERE/'four.json')
    p.add_argument('--show',action='store_true')
    p.add_argument('--order',type=int,default=15)
    p.add_argument('--degree',type=int,default=22)
    p.add_argument('--extra',type=float,default=0.)
    args=p.parse_args()
    w=load(args.witness)
    for row in w['caps']:
        case=setup(row)
        for B in [case['t']+.005,1.37,1.40,1.43,1.48,1.529]:
            if B>case['t']:
                fit(case,B,args.order,args.degree,args.show,args.extra)
