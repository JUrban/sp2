"""Generate candidate cap data. The certificates do not depend on this search."""
import numpy as np
from scipy.optimize import minimize

def constraint(x):
    a,b=np.exp(x.reshape(2,-1))
    u,v=a*(1+a),b*(1+b)
    prod=np.prod(u[:,None]-v,axis=1)
    den=np.prod(u[:,None]-u+np.eye(len(a)),axis=1)
    return 2*sum(prod/den/(np.sqrt(u)*(1+2*a)))

def objective(x):
    z=np.exp(x)
    ha,hb=((1+z)*np.log1p(z)-z*x).reshape(2,-1)
    return 2*sum(ha-hb)

def optimize(radius,x):
    target=1-.31830985/radius+2e-8
    sol=minimize(objective,x,method='SLSQP',jac='cs',
                 constraints=[{'type':'eq','fun':lambda z:constraint(z)-target}],
                 options={'ftol':2e-14,'maxiter':300})
    print(radius,sol.success,objective(sol.x)-1-np.log(radius),constraint(sol.x)-target)
    print([f'{v:.11g}' for v in np.exp(sol.x)])
    return sol.x

if __name__=='__main__':
    x0=np.log([.13959319,.0018161131,.00002014688,.01520530034,.00020930604,.000001031069])
    x=x0.copy()
    for radius in [.75,.74,.73,.72,.71,.70,.69,.68,.67,.66]:
        x=optimize(radius,x)
    x=x0.copy()
    for radius in [.755,.76,.764,.766,.767,.768,.769,.77]:
        x=optimize(radius,x)
