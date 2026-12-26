"""Numerical radial LP with weighted Fekete interpolation."""
import csv, json, math, sys, time
from fractions import Fraction
from pathlib import Path
import numpy as np
from flint import arb, arb_mat, fmpq as Q, ctx
from scipy.special import roots_genlaguerre
from scipy.linalg import qr
import highspy
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT / 'far'))
sys.path.insert(0,str(ROOT / 'high'))
sys.path.insert(0,str(ROOT))
import certify
from high import verify as high

def get_source(n):
    directory='high' if n<=96 else 'beyond' if n<=128 else 'far'
    return json.loads((ROOT/directory/'certificates'/f'd{n}.json').read_text())

def previous():
    with (ROOT/'results.csv').open() as f:
        return {int(row['dimension']): row['density_strict_upper'] for row in csv.DictReader(f)}

def fejer(n,d,wall):
    """Maximize weighted Vandermonde by Newton, optionally fixing left endpoint."""
    nodes=roots_genlaguerre(d+1,n-3)[0]
    if nodes[0]>wall:
        return nodes
    nodes=wall + np.r_[0,roots_genlaguerre(d,1)[0]]
    m=n/2-1
    for _ in range(50):
        u=nodes[1:]
        inv=1/(u[:,None]-u[None,:]+np.eye(d))-np.eye(d)
        score=inv.sum(axis=1)+m/u+1/(u-wall)-0.5
        hessian=np.diag((inv**2).sum(axis=1)+m/u**2+1/(u-wall)**2)-inv**2
        step=np.linalg.solve(hessian, score)
        if max(abs(step))<1e-10:
            break
        while min(np.diff(nodes+np.r_[0,step]))<=0:
            step/=2
        nodes[1:]+=step
    return nodes

def vector(n,d,t):
    x=arb(t)
    a=arb(n)/2
    p=[arb(1),1-x/a]
    for j in range(1,d):
        p.append(((2*j+a-x)*p[-1]-j*p[-2])/(a+j))
    return p

def floats(A):
    return np.array(A.tolist(),dtype=float)

class Projector:
    def __init__(self,n,d,s,unit,debug=False):
        now=time.monotonic
        t0=now()
        self.n=n; self.d=d; self.s=s; self.unit=unit
        self.nodes=[fejer(n,d,t) for t in (s,0.)]
        self.logs=[]; self.signs=[]
        q=[]
        for side,points in enumerate(self.nodes):
            diff=points[:,None]-points[None,:]+np.eye(d+1)
            w=(n/2-1)*np.log(points)-points/2-math.lgamma(n/2)-n/2*math.log(2)
            w+=math.log(20 if side==0 else 300/unit)
            self.logs.append(np.log(abs(diff)).sum(axis=1)+w)
            self.signs.append((-1.)**np.arange(d,-1,-1))
            for x,logw in zip(points,w):
                weight=arb(math.exp(logw))
                q.append([v*weight*(-1 if side and i%2==0 else 1) for i,v in enumerate(vector(n,d,x))])
        q.extend([[arb(1/unit)]*(d+1),[arb(-1)**i for i in range(d+1)]])
        a=arb_mat(q)
        g=a.transpose()*a
        t1=now()
        proj=a*g.inv()*a.transpose()
        t2=now()
        _,_,piv=qr(floats(proj),pivoting=True,mode="economic")
        self.converter=arb_mat([q[i] for i in piv[:d+1]]).inv()
        transformed=floats(a*self.converter)
        self.initial=transformed[:-2].reshape(2,d+1,d+1)
        self.objective=transformed[-2]
        self.normalization=transformed[-1]
        if debug:
            print("Projected",t1-t0,t2-t1,now()-t2,np.max(abs(transformed)),np.linalg.norm(self.objective),np.linalg.norm(self.normalization),flush=True)

    def evaluate(self,pts,side):
        x=self.nodes[side]
        diff=pts[:,None]-x[None,:]
        idx=np.argmin(abs(diff),axis=1)
        fixed=np.abs(diff[np.arange(len(pts)),idx])<1e-10
        diff[fixed,idx[fixed]]=1.
        weights=-np.log(abs(diff))-self.logs[side]
        norm=weights.max(axis=1)
        rows=np.exp(weights-norm[:,None])*np.sign(diff)*self.signs[side]
        rows*=np.prod(np.sign(diff),axis=1)[:,None]
        rows[fixed,:]=0.
        rows[fixed,idx[fixed]]=1.
        logfactor=norm+np.log(abs(diff)).sum(axis=1)
        w=(self.n/2-1)*np.log(np.maximum(pts,1e-200))-pts/2-math.lgamma(self.n/2)-self.n/2*math.log(2)
        w+=math.log(20 if side==0 else 300/self.unit)
        logfactor[fixed]=-w[fixed]
        result=rows@self.initial[side]
        bad=np.max(abs(result),axis=1)<1e-3
        if bad.any():
            raw=arb_mat([[v*(-1 if side and i%2==0 else 1) for i,v in enumerate(vector(self.n,self.d,t))] for t in pts[bad]])
            precise=raw*self.converter
            for i,row in zip(np.flatnonzero(bad),precise.tolist()):
                scale=max(map(abs,row))
                result[i]=[float(v/scale) for v in row]
                logfactor[i]=float(scale.log())
        return result,logfactor

def rat(x):
    return str(Fraction(x))

def ff(x):
    return float(Fraction(x))

def profile_cap(n,source):
    profile=source if n>96 else high.kernel(n,source)
    c,x,f=[np.array(list(map(ff,profile[key]))) for key in ('gegenbauer','knots','phi')]
    split=profile.get('split',len(x))
    def cap(v,amplitude):
        h=amplitude*np.exp(-np.interp(v-1,x,f))
        g=h*(2-h)
        if split<len(x):
            outer=h*(2*ff(profile['w'][0])-ff(profile['k'])**2*h)
            g=np.where(v-1>x[split]+1e-10,outer,np.where(v-1>x[split]-1e-10,np.minimum(g,outer),g))
        return np.where(v-1>=x[-1]-1e-10,0,g/c.sum())
    return x,cap

class Model:
    def __init__(self,P,margin,algorithm="simplex"):
        solver=highspy.Highs()
        size=P.d+2
        columns=np.arange(size,dtype=np.int32)
        for key,value in {
            'output_flag':False,'threads':1,'presolve':'off','solver':algorithm,
            'run_crossover':'off','small_matrix_value':1e-12,
            'dual_feasibility_tolerance':1e-10,'primal_feasibility_tolerance':1e-10,
        }.items():
            solver.setOptionValue(key,value)
        solver.addVars(size,np.r_[np.full(size-1,-100.),0.],np.full(size,100.))
        solver.changeColsCost(size,columns,np.r_[P.objective,1.])
        solver.addRow(1.,1.,size-1,columns[:-1],P.normalization)
        solver.addRow(1e-10,math.inf,size-1,columns[:-1],P.objective)
        self.solver=solver; self.columns=columns; self.margin=margin

    def update(self,rows):
        m,size=rows.shape
        solver=self.solver
        solver.addRows(m,np.full(m,-np.inf),np.full(m,-self.margin),m*size,
                       np.arange(0,m*size,size,dtype=np.int32), np.tile(self.columns,m),rows.ravel())
        solver.run()
        if solver.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
            raise ValueError(solver.getModelStatus())
        solution=solver.getSolution()
        stale=(2+np.flatnonzero(np.asarray(solution.row_value)[2:] < -max(1e-5,100*self.margin))).astype(np.int32)
        solver.deleteRows(len(stale),stale)
        return np.array(solution.col_value)

def fit(n,d,s,amplitude=1.,margin=1e-8,debug=False):
    ctx.prec=448
    source=get_source(n)
    upper=float(previous()[n])
    unit=upper*math.exp(math.lgamma(1+n/2)-n/2*math.log(s/8))
    P=Projector(n,d,s,unit,debug)
    x,cap=profile_cap(n,source)
    edges=(x+1)*s
    def rows(points):
        both=np.empty((len(points),d+2))
        for side,mask in enumerate((points>=s-1e-5,points<s-1e-5)):
            pts=abs(points[mask])
            result,logratio=P.evaluate(pts,side)
            both[mask,:-1]=result
            if side==0:
                v=pts/s
                w=cap(v,amplitude)
                y=np.zeros(len(v))
                ok=w>0
                y[ok]=unit*np.exp(pts[ok]/2-logratio[ok])*w[ok]
                both[mask,-1]=-y
            else:
                both[mask,-1]=0.
        return both/np.linalg.norm(both,axis=1,keepdims=True)
    total=time.monotonic()
    def grid(k):
        a,b=P.nodes
        def dense(x):
            return np.interp(np.arange(k*d+1)/k,np.arange(d+1),x)
        return np.unique(np.r_[dense(a),-dense(b),np.linspace(edges[:-1],edges[1:],k*4).ravel(),np.linspace(s,s+12,15*k),
                -np.linspace(0,b[0],8),np.geomspace(a[-1],1e6,22),-np.geomspace(b[-1],1e6,22)])
    samples=grid(14)
    mesh=rows(samples)
    model=Model(P,margin)
    z=model.update(rows(grid(3)))
    for k in range(40):
        v=mesh@z
        idx=np.flatnonzero((v[:-2]<v[1:-1]) & (v[1:-1]>=v[2:]))+1
        idx=idx[samples[idx-1]*samples[idx+1]>0]
        nearby=samples[idx].copy()
        delta=(samples[idx+1]-samples[idx-1])/2
        for _ in range(5):
            local=rows(np.r_[nearby-delta,nearby,nearby+delta]).reshape(3,len(idx),-1)
            left,center,right=local@z
            curv=left+right-2*center
            shift=np.where(curv<0,np.clip((left-right)/2/np.minimum(curv,-1e-50),-1,1),0)
            nearby+=shift*delta
            delta*=.12
        cutters=rows(np.r_[nearby,samples[idx],edges,samples[0],samples[-1]])
        violations=cutters@z
        if debug:
            print(k,np.max(violations),np.max(abs(z)),P.objective@z[:-1]+z[-1],z[-1],time.monotonic()-total,flush=True)
        if max(violations)<-.2*margin:
            break
        z=model.update(cutters[violations>=-.5*margin])
    else:
        raise ValueError('iteration limit')
    actual=P.converter*arb_mat([[arb(v)] for v in z[:-1]])
    coefficients=[Q((u.mid()*2**200).floor().unique_fmpz(),2**200) for u in actual.entries()]
    charge=Q(rat(unit*z[-1]))
    candidate={**source,'s0':rat(s),'C':str(charge),'amplitude':rat(amplitude),'laguerre':list(map(str,coefficients))}
    objective=float((sum(coefficients)+charge)/(sum(coefficients[::2])-sum(coefficients[1::2])))
    return candidate, objective/unit

if __name__=="__main__":
    n,d=map(int,sys.argv[1:3])
    s=float(sys.argv[3])
    candidate,ratio=fit(n,d,s,debug=True)
    print("ratio",ratio)
    (HERE/'trial.json').write_text(json.dumps(candidate))
