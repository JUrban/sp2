"""Refit the scalar part of a BV3 base subject to a weighted cyclic test."""
from hybrid import *
from shrink import Shrink
from export import encode
from certificate import number,approx
from scipy.optimize import linprog
import copy

def shape(m,c,k,grid=44):
    axis=np.linspace(0,1,grid)
    v=1+(.5/(1-c)-1)*axis**1.5
    i,j=np.triu_indices(len(v))
    u,v=v[i],v[j]
    return (m.raw((u+v-1)/(2*np.sqrt(u*v)))+u[:,None]**k*m.raw((1+v-u)/(2*np.sqrt(v)))+v[:,None]**k*m.raw((1+u-v)/(2*np.sqrt(u))))/(1+u[:,None]**k+v[:,None]**k)

def optimize(m,c,k,margin=3e-6):
    A=np.vstack([shape(m,c,k),m.raw(np.linspace(-1,.5,100))])
    for it in range(24):
        r=linprog(m.obj,A_ub=A,b_ub=np.full(len(A),-1-margin),options=dict(threads=1,dual_feasibility_tolerance=1e-10,primal_feasibility_tolerance=1e-10))
        if not r.success: raise ValueError(r.message)
        z=r.x
        f=m.P@z+1
        j=np.where((f[1:-1]>=f[:-2])&(f[1:-1]>=f[2:])&(f[1:-1]>-2*margin))[0]+1
        x=m.grid[j]+.00015*(f[j-1]-f[j+1])/(f[j-1]+f[j+1]-2*f[j])
        add=m.raw(x)
        if np.max(add@z+1,initial=-1)<-margin*.7:break
        A=np.vstack([A,add])
    print(m.n,'cos',c,'k',k,'M',round(r.fun+1,7),'s',z[0],flush=True)
    return z

def candidate(m,c,z):
    w=copy.deepcopy(m.w)
    w['s0_hex']=float(c).hex()
    w['a']=[encode(dyad(x)) for x in z[1:]]
    s=dyad(z[0])
    def modify(x): return encode(s*number(x))
    w['b']={k:modify(x) for k,x in w['b'].items()}
    for G in w['G']:
        G['entries']=[[modify(x) for x in row] for row in G['entries']]
    return w

def fitpowers(n,file,out,powers,angles,trial=False):
    m=Shrink(json.loads(Path(file).read_text()))
    assert n==m.n
    rows=[]
    for c in angles or [m.c]:
        assert c<=m.c
        for k in powers:
            z=optimize(m,c,k)
            if trial: continue
            row=dict(cap=candidate(m,c,z),power=k,variance=True)
            with TemporaryDirectory() as tmp:
                exe=Path(tmp)/'bv3'
                exe.symlink_to(HERE/'bv3')
                try:
                    bound=weighted_caps([row],n,exe)
                except AssertionError as e:
                    print(c,k,str(e)[:150],flush=True)
                    continue
                rows.append(row)
                print(c,k,'verified',bound[0][:3],float(bound[0][3]),flush=True)
    Path(out).write_text(json.dumps(dict(weighted=rows)))
    return rows

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('file')
    p.add_argument('out')
    p.add_argument('--powers',type=int,nargs='+',default=[8,10,12,14,16,18,20])
    p.add_argument('--angles',type=float,nargs='+',default=[])
    p.add_argument('--fit',action='store_true')
    p.add_argument('--trial',action='store_true')
    opt=p.parse_args()
    rows=fitpowers(opt.n,opt.file,opt.out,opt.powers,opt.angles,opt.trial)
    if opt.fit and rows: combine(opt.n,HERE/f'certificates/d{opt.n}.json',rows)

