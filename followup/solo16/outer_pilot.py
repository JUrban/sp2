"""Numerical comparison of separate and cyclic outer-outer restrictions."""
from fit_layer import *

def rows(t,k,B,ind,si,n=17,sym=False):
    a=t+(B-t)*np.linspace(0,1,n)
    i,j=np.triu_indices(len(a))
    b,c,r=np.broadcast_arrays(a[i,None],a[j,None],np.linspace(1,t,48))
    b,c,r=b.ravel(),c.ravel(),r.ravel()
    x=(b+c-r)/(2*np.sqrt(b*c))
    y=(r+b-c)/(2*np.sqrt(r*b))
    z=(r+c-b)/(2*np.sqrt(r*c))
    H=(basis(ind,y)+basis(ind,z))*.001*r[:,None]**(-k)
    return H,basis(si,x)

def compare(case,B,deg=22,mode=0):
    p,f,t,N,k,M,a=[case[key] for key in ('p','f','t','N','k','M','a')]
    B=float(B)
    a=np.r_[a,np.zeros(max(deg-len(a)+1,0))][:deg+1]
    ind=np.flatnonzero(a>1e-8)
    si=np.arange(deg+1)
    R=.5*np.sqrt(B/t) if mode<2 else .5*np.sqrt(t/B)
    E=1-.5/B if mode==0 else 1-.5*t/B
    mesh=31
    trig=triangle_rows(case,B,ind,R,mesh)
    hv=cp.Variable(len(ind))
    m=cp.Variable(deg+1)
    G=basis(ind,np.linspace(-1,R,1001))
    V=basis(si,np.linspace(-1,E,951))
    cons=[G@hv<=-2e-4,V@m<=-2e-8,m>=0,cp.square(hv*.001/np.sqrt(a[ind]))<=m[ind],trig@hv<=987]
    if mode:
        H,X=rows(t,k,B,ind,si,n=8)
        cons.append(H@hv+X@m<=-2e-8)
    objective=2*M*.001*hv[0]-cp.sum(m)
    prob=cp.Problem(cp.Maximize(objective),cons)
    prob.solve(solver='CLARABEL',tol_gap_abs=1e-8,tol_gap_rel=1e-8,tol_feas=1e-10,max_iter=150)
    assert hv.value is not None,prob.status
    return np.array([prob.value,hv.value[0]*.001,m.value.sum()])

if __name__=="__main__":
    w=load(HERE/'frontier.json')
    for idx in (0,2,4,6):
        case=setup(w['caps'][idx])
        for delta in (.004,.025,.05,.077):
            B=case['t']+delta
            if B>1.53:continue
            val=np.array([compare(case,B,mode=i) for i in range(3)])
            print('%.4f B %.4f'%(case['t'],B),val[:,0].round(5),'eta',val[:,1].round(6),'m',val[:,2].round(5),flush=True)
