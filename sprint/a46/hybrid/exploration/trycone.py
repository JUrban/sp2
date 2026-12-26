"""Exploratory search for an obstruction to the capped-cone occupancy bound."""
import numpy as np
from itertools import product
from scipy.optimize import minimize
rng=np.random.default_rng(42)
def run(sig,counts,tries=50):
    labels=np.repeat(np.arange(3),counts)
    kinds=np.concatenate([np.arange(c)%2 for c in counts])
    i,j=np.triu_indices(len(labels),1)
    k=np.maximum(labels[i],labels[j])
    r=np.where(labels[i]==labels[j],1+(kinds[i]==kinds[j]),np.array(sig)[np.minimum(labels[i]+labels[j]-1,2)])
    def con(x):
        p=x[3:].reshape(-1,2)
        d=np.linalg.norm(p,axis=1)
        vals=np.bincount(labels,np.maximum(0,1-d))
        return np.r_[vals-x[:3],1-x[:3],np.sum((p[i]-p[j])**2,axis=1)-r]
    def jac(x):
        p=x[3:].reshape(-1,2)
        d=np.linalg.norm(p,axis=1)
        J=np.zeros([6+len(i),len(x)])
        J[:3,:3]=J[3:6,:3]=-np.eye(3)
        J[labels,3+2*np.arange(len(d))]=np.where(d>=1,0,-p[:,0]/d)
        J[labels,4+2*np.arange(len(d))]=np.where(d>=1,0,-p[:,1]/d)
        for t in (0,1):
            J[6+np.arange(len(i)),3+t+2*i]=2*(p[i,t]-p[j,t])
            J[6+np.arange(len(j)),3+t+2*j]=2*(p[j,t]-p[i,t])
        return J
    best=0
    for _ in range(tries):
        a=rng.uniform(0,2*np.pi,len(labels))
        x0=np.r_[np.zeros(3),np.column_stack((np.cos(a),np.sin(a))).ravel()*.7]
        grad=np.zeros(len(x0));grad[:3]=-1
        sol=minimize(lambda x:-sum(x[:3]),x0,jac=lambda x:grad,method='SLSQP',constraints=[dict(type='ineq',fun=con,jac=jac)],options={'ftol':1e-10,'maxiter':200})
        if sol.success and -sol.fun>best:
            best=-sol.fun;details=sol.x
        if best>2+1e-6:
            print(sig,counts,best,details,flush=True)
            return True
    print(sig,counts,best,flush=True)
if __name__=="__main__":
    for sig in [[.25,1,1.25],[.5,1,1],[.75,.75,1],[.25,.5,1.75],[.5,.75,1.25],[.5,.5,1.5]]:
        for counts in [[2,2,2],[3,3,3],[4,4,4],[2,2,1]]:
            if run(sig,counts,30):break
