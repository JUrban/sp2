"""Generate and fit a family of average count proofs for selected shell cutoffs."""
from shrink import Shrink
from pathlib import Path
import tempfile,json,sys
from fit import run
from certificate import HERE

def sweep(n,points,files):
    models=[Shrink(json.loads(Path(f).read_text())) for f in files]
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        paths=[]
        for i,c in enumerate(sorted(set(points))):
            dest=str(Path(tmp)/f'shell{i}')
            ans=[]
            for m in models:
                if c<=m.c:
                    z=m.solve(c)
                    ans.append((z@m.obj,m))
            assert ans
            best=min(ans,key=lambda p:p[0])[1]
            best.export(c,dest)
            paths.append(dest+'.json')
        run(n,paths)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int)
    parser.add_argument('files',nargs='+')
    parser.add_argument('--points',type=float,nargs='+',required=True)
    sweep(**vars(parser.parse_args()))
