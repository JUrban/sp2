"""Combine one BV3 wide shell with a contribution from the short angular kernel."""
from hybrid import *
from correct import find
from certificate import positive,gegen,polynomial

def joint_entry(w,scale):
    n=w['dim']
    x,y,c=kernel(ref.read(A09/f'certificates/d{n}.json'))
    cut=dyad(.5*(1-float(x[-1]))-1e-5)
    A=sum(a*g/g(1) for a,g in zip(c,gegen(n,len(c)-1)))
    p,N=polynomial(w)
    positive(-p-scale*A,Q(-1),cut)
    positive(-p,cut,Q(1,2))
    T=.5/(1-float.fromhex(w['s0_hex']))
    phi=np.interp(T-1,list(map(float,x)),list(map(float,y)))
    entry=find(w,36,math.ceil(phi*T/(T-1)))
    entry.update(joint=dict(cut=str(cut),scale=str(scale)))
    return entry

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('file')
    p.add_argument('scale')
    p.add_argument('out')
    p.add_argument('--fit',action='store_true')
    opt=p.parse_args()
    w=json.loads(Path(opt.file).read_text())
    rows=[joint_entry(w,dyad(float(opt.scale)))]
    Path(opt.out).write_text(json.dumps(dict(weighted=rows)))
    if opt.fit: combine(w['dim'],HERE/f"certificates/d{w['dim']}.json",rows)
