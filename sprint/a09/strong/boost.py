"""Generate coupled shell inequalities and solve a common radial fit."""
from couple import optimize
from certificate import *
from strong_verifier import compact,round_up
from fit import save
import tempfile,sys

def boost(n,source=None,inner=1,minimum=.505,cap=.3,files=None,points=None):
    from compact import build
    data=build(points,files) if files else json.loads(Path(source or HERE/f'certificates/d{n}.json').read_text())
    shells,caps=data['shells'],data['caps']
    assert all(w['dim']==n for w in caps)
    parts=list(map(family,caps))
    counts=[]
    for i,s in enumerate(shells):
        k=s['base']
        s.pop('inner',None)
        s.pop('q',None)
        c,p,N=family_polynomial(caps[k],parts[k],s)
        T,count=round_up(1/(2*(1-dyad(c))),N)
        if c>=minimum and i>=inner:
            j=i%inner
            L,B=counts[j]
            coeff=optimize(n,p,count,T,L,B,cap=cap)
            count,alpha=adjustment(count,B,coeff)
            s.update(q=list(map(str,coeff)),inner=j)
        counts.append((T,count))
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        exe.symlink_to(HERE/'bv3')
        alpha=[]
        checked=compact(caps,shells,n,exe,alpha)
    assert counts==checked
    save(n,caps,counts,shells=shells,alpha=alpha)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int)
    parser.add_argument('--source')
    parser.add_argument('--inner',type=int,default=1)
    parser.add_argument('--minimum',type=float,default=.505)
    parser.add_argument('--cap',type=float,default=.3)
    parser.add_argument('--files',nargs='+')
    parser.add_argument('--points',type=float,nargs='+',default=[])
    parser.add_argument('--grid',type=int,nargs=3)
    args=vars(parser.parse_args())
    grid=args.pop('grid')
    if grid: args['points'].extend(i/10000 for i in range(grid[0],grid[1]+1,grid[2]))
    boost(**args)
