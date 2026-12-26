"""Optional numerical LP on the secant supports. No proof checker imports this.

Requires highspy and numpy. The objective uses d=2 and unrounded weights.
It minimizes the largest sampled excess over the Fourier line targets,
with a common real pole and samples of the real, angular and local tests.
The columns used here are those retained after the support search.
"""
import numpy as np
import highspy
import data


def samples(pole):
    radii = np.r_[pole+np.geomspace(.0001,.05,30),
                  np.linspace(pole+.05,1.45,121), np.geomspace(1.47,50,12)]
    ang = np.r_[np.arange(.005,1.1,.025), np.geomspace(1.12,12,24)]
    r,u = np.meshgrid(radii,ang)
    near = pole + np.r_[np.geomspace(.00001,.001,4), np.arange(.001,.009,.001),
                        np.arange(.009,.028,.002)]
    fine = np.r_[np.arange(.012,.097,.0015), np.arange(.097,1.28,.006)]
    s,v = np.meshgrid(near,fine)
    return radii, np.r_[r.ravel(),s.ravel()], np.r_[u.ravel(),v.ravel()]


def problem():
    D = float(data.D)
    g = (1+np.hypot(D,1)-D)/4
    a,b,old = np.asarray(data.factors, dtype=float).T
    signs = np.sign(old)
    pole_id = np.flatnonzero(b==0).item()
    pole = a[pole_id]

    def logq(z):
        t = np.asarray(z).reshape(-1,1)
        return np.log(np.maximum(1e-14,np.abs(((t-a)**2+b*b)/((.5-a)**2+b*b))))

    def first(z):
        t = np.asarray(z).reshape(-1,1)
        return 2*(t-a)/((t-a)**2+b*b)

    def second(z):
        t = np.asarray(z).reshape(-1,1)
        return 2/((t-a)**2+b*b)-first(z)**2

    # Angular and real-axis constraints.
    R,r,u = samples(pole)
    A = (logq(r*(1+1j*u))-logq(r))/(.5*np.log1p(u*u)[:,None])
    rhs = .998-6e-7*np.log1p((u*r/(r-pole))**2)/np.log1p(u*u)
    T = np.r_[pole+np.geomspace(.0001,.05,30),np.linspace(pole+.05,1.45,155),
              np.geomspace(1.6,60,20)]
    A = np.vstack([A,-R[:,None]**2*second(R),-logq(T),-second(.5)])
    rhs = np.r_[rhs,np.full(len(R),.9),-.0001*np.minimum((T-.5)**2,1),-.0002]

    # Sample Fourier lines. Restore the padding taken out before certification.
    mesh = []
    for beta,B,_,_ in np.asarray(data.lines[1:],dtype=float):
        count = 1901 if abs(beta-g)<.001 else 671
        y = np.r_[np.linspace(0,.75,count),np.linspace(.76,1.6,61)]
        mesh.append((beta+1j*y,np.full(len(y),B+7e-6)))
    w,L = (np.concatenate(part) for part in zip(*mesh))
    z = .5+(D-1)/(8*w)
    goal = (np.log(abs(w))+2*np.log(abs(2*z))+L)/2
    matrix = np.block([[logq(z),-np.ones((len(z),1))],[A,np.zeros((len(A),1))]])
    matrix[:,:-1] *= signs
    eq = np.r_[first(.5)[0]*signs,0.]
    return matrix,np.r_[goal,rhs],eq,signs,pole_id


def search():
    A,b,eq,signs,pole_id = problem()
    opt = highspy.Highs()
    opt.setOptionValue("threads",1)
    opt.setOptionValue("output_flag",False)
    opt.setOptionValue("primal_feasibility_tolerance",2e-9)
    opt.setOptionValue("dual_feasibility_tolerance",2e-9)
    n = A.shape[1]
    cols = np.arange(n,dtype=np.int32)
    lower = np.r_[np.zeros(n-1),-np.inf]
    upper = np.full(n,np.inf)
    lower[pole_id],upper[pole_id] = 1e-6,.002
    opt.addVars(n,lower,upper)
    opt.changeColCost(n-1,1.)
    opt.addRow(0,0,n,cols,eq)
    opt.addRow(.01,.89,n,cols,np.r_[2*signs,0.])

    # Work with a small subset and add the most violated rows.
    rows = np.unique(np.r_[np.arange(0,len(b),41),np.arange(len(b)-210,len(b))])
    used = np.zeros(len(b),dtype=bool)
    for _ in range(100):
        used[rows] = True
        k = len(rows)
        opt.addRows(k,np.full(k,-np.inf),b[rows],k*n,
                    np.arange(k+1,dtype=np.int32)*n,np.tile(cols,k),A[rows].ravel())
        opt.run()
        if opt.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
            raise RuntimeError(opt.getModelStatus())
        sol = np.asarray(opt.getSolution().col_value)
        error = A@sol-b
        error[used] = -np.inf
        if error.max()<1e-8:
            return sol[:-1]*signs,2*sol[-1]
        args = np.argsort(-error)
        rows = args[error[args]>5e-9][:55]
    raise RuntimeError("Iteration limit")


if __name__=="__main__":
    v,score = search()
    print("Sampled maximum Fourier excess",score,"degree ratio",2*sum(v))
    print("Maximum change in weight",max(abs(v-np.asarray(data.factors,dtype=float)[:,2])))
