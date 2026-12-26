"""Refit exact scalar multiples of several BV3 bases on nested shells."""
from shrink import Shrink
from export import encode
from certificate import dyad, HERE
from fit import save
from strong_verifier import compact
from pathlib import Path
import tempfile, argparse,json

def build(points,files,margin=1e-6):
    models=[Shrink(json.loads(Path(f).read_text())) for f in files]
    shells=[]
    for c in sorted(set(points)):
        ans=[]
        for i,m in enumerate(models):
            if c<=m.c:
                z=m.solve(c,margin=margin)
                ans.append((z@m.obj,i,z))
        assert ans
        _,i,z=min(ans,key=lambda p:p[0])
        shells.append(dict(base=i,s0_hex=float(c).hex(),scale=float(z[0]).hex(),
                           a=[encode(dyad(t)) for t in z[1:]]))
    ids=sorted({shell['base'] for shell in shells})
    caps=[models[i].w for i in ids]
    for shell in shells: shell['base']=ids.index(shell['base'])
    return dict(caps=caps,shells=shells)

def sweep(n,points,files,margin=1e-6,amp=None):
    data=build(points,files,margin)
    caps,shells=data["caps"],data["shells"]
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        exe.symlink_to(HERE/'bv3')
        constraints=compact(caps,shells,n,exe)
    save(n,caps,constraints,shells=shells,amp=amp)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int)
    parser.add_argument('files',nargs='+')
    parser.add_argument('--points',type=float,nargs='+',default=[])
    parser.add_argument('--margin',type=float,default=1e-6)
    parser.add_argument('--amp',type=float)
    parser.add_argument('--grid',type=int,nargs=3,metavar=('START','END','STEP'))
    args=vars(parser.parse_args())
    grid=args.pop('grid')
    if grid: args['points'].extend(i/10000 for i in range(grid[0],grid[1]+1,grid[2]))
    sweep(**args)
