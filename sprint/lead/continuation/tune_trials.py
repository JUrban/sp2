"""Optional numerical tuning near the dimension transitions. Proof uses frozen decimal rows."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'a57/strong'))
from tune import grad,score
from ranges import cases

def fit(n,k,jmax):
    rows,w,nu,d,J=cases[k]
    p=len(w)+2
    m=n-2*p-1
    base=np.array(rows,float)
    alpha=base[-1]*m
    t=np.log(base)
    fun=lambda v: grad(np.exp(v))
    Hess=np.array([fun(t+v)-fun(t-v) for v in np.eye(len(t))*1e-6])*m/.000002
    q,v=np.linalg.eigh(Hess)
    scale=v/np.sqrt(np.maximum(.1,abs(q)))
    def params(vec):
        rows1=base*np.exp(scale@vec[:len(base)])
        width=np.asarray(w)*np.exp(.3*vec[len(base):-3])
        center=(rows1[-1]*m+d)*np.exp(vec[-3]*.5/np.sqrt(alpha))
        e=nu*np.exp(.4*vec[-2])
        return rows1,[*width,0],(jmax,center,e),8.30+.08*vec[-1]
    def objective(vec):
        row,w1,ds,l=params(vec)
        try:
            v=score(n,n,row,w1,L0=l,shape=[7]*(p-2)+[0],discrete=ds,wall=True)
            return (float(v.upper())-2.8)*n**(1/3)
        except (AssertionError,ValueError):
            return 1e4+sum(vec*vec)
    res=minimize(objective,np.zeros(3*p),method='BFGS',options={'eps':1.e-4,'gtol':.0003,'maxiter':30})
    row,w1,ds,l=params(res.x)
    entry=list(map(float,row)),list(map(float,w1[:-1])),float(ds[2]),float(ds[1]-row[-1]*m),jmax,float(l)
    print(n,k,jmax,res.nfev,res.fun/n**(1/3)+2.8,entry,flush=True)

if __name__=="__main__":
    for job in sys.argv[1:]:
        fit(*map(int,job.split(',')))
