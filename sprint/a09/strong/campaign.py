"""Refit a collection of verified wide-shell entries together."""
from upgrade import *

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('files',nargs='+')
    p.add_argument('--margin',type=float,default=1.4e-6)
    p.add_argument('--source')
    opt=p.parse_args()
    rows=[]
    for f in opt.files:
        rows.extend(json.loads(Path(f).read_text())['weighted'])
    assert all(row['cap']['dim']==opt.n for row in rows)
    if opt.margin:
        with TemporaryDirectory() as tmp:
            exe=Path(tmp)/'bv3'
            exe.symlink_to(HERE/'bv3')
            rows=[improve(row,opt.margin,exe) for row in rows]
    combine(opt.n,opt.source or HERE/f'certificates/d{opt.n}.json',rows)
