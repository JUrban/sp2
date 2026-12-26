"""Refit the scalar harmonics and 2-by-2 block of a joint witness."""
from hybrid import *
from certificate import number,polynomial
from correct import find
from tune import shape
from shrink import Shrink
from export import encode
from scipy.special import eval_gegenbauer
from scipy.optimize import linprog
import copy

# Reweighting after sprint/a19/bv3/weighted_fit.py and a02/bv3/jmodel.py.
def scaled(m,z,t):
    n0=z@m.obj
    alpha=dyad(1/math.sqrt((1-t)**2+4*t*n0))
    u=alpha*dyad(t)
    v=(alpha-1-u)/2
    w=copy.deepcopy(m.w)
    w['b']={'b11':encode(u),'b01':encode(v),'b00':encode(v*v/u+dyad(1e-18))}
    s=alpha*dyad(z[0])
    w['a']=[encode(alpha*dyad(x)) for x in z[1:]]
    for block in w['G']:
        block['entries']=[[encode(s*number(x)) for x in row] for row in block['entries']]
    return w

def solve(m,scale,k,margin=8e-7):
    n=m.n
    x,y,a=kernel(ref.read(A09/f'certificates/d{n}.json'))
    cut=.5*(1-float(x[-1]))-1e-5
    i=np.arange(len(a))
    fac=np.array(list(map(float,a)))/eval_gegenbauer(i,(n-2)/2,1)
    def allowance(x):
        A=eval_gegenbauer(i,(n-2)/2,x[:,None])@fac
        return -scale*A*(x<cut)
    r=np.r_[np.linspace(-1,.5,301),cut]
    G=m.P
    A=allowance(m.grid)
    cyc=shape(m,m.c,k,grid=20)
    for it in range(24):
        b=allowance(r)-1-margin
        res=linprog(m.obj,A_ub=np.vstack([m.raw(r),cyc]),b_ub=np.r_[b,np.full(len(cyc),-1-margin)],
                    bounds=[(1e-5,None)]+[(0,None)]*(len(m.obj)-1),
                    options=dict(threads=1,primal_feasibility_tolerance=1e-10,dual_feasibility_tolerance=1e-10))
        if not res.success:raise RuntimeError(res.message)
        z=res.x
        f=G@z+1-A
        j=np.where((f[1:-1]>=f[:-2])&(f[1:-1]>=f[2:])&(f[1:-1]>-2*margin))[0]+1
        x=m.grid[j]+.00015*(f[j-1]-f[j+1])/(f[j-1]+f[j+1]-2*f[j])
        add=m.raw(x)
        if np.max(add@z+1-allowance(x),initial=-1)<-margin*.7:break
        r=np.r_[r,x]
    return z,cut

def prepare(path,scale,k,tm):
    w=json.loads(Path(path).read_text())
    m=Shrink(w)
    z,cut=solve(m,scale,k)
    print(path,scale,k,round(z@m.obj+1,7),round(z[0],6),flush=True)
    q=scaled(m,z,tm*z[0]/3)
    print('scaled N',float(polynomial(q)[1]),flush=True)
    return q

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('scale',type=float)
    p.add_argument('power',type=int)
    p.add_argument('--tm',type=float,default=5e-7)
    p.add_argument('--out')
    p.add_argument('--fit',action='store_true')
    opt=p.parse_args()
    q=prepare(opt.file,opt.scale,opt.power,opt.tm)
    if opt.out: Path(opt.out).write_text(json.dumps(q))
    if opt.fit:
        from joint_fit import joint_entry
        rows=[joint_entry(q,dyad(opt.scale))]
        n=q['dim']
        combine(n,HERE/f'certificates/d{n}.json',rows)
