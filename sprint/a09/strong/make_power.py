"""Find a certified integer power for each available spherical block."""
from hybrid import *
from weighted_fit import power_for

def prepare(n,files,out):
    rows=[]
    for f in files:
        w=json.loads(Path(f).read_text())
        k=max(1,power_for(w)-1)
        for i in range(k,k+10):
            row=dict(cap=w,power=i,variance=True)
            with TemporaryDirectory() as tmp:
                exe=Path(tmp)/'bv3'
                exe.symlink_to(HERE/'bv3')
                try:
                    bound=weighted_caps([row],n,exe)
                except AssertionError as e:
                    print(f,i,str(e)[:100],flush=True)
                    continue
                rows.append(row)
                print(f,i,'verified',bound[0][:3],float(bound[0][3]),flush=True)
                break
        else: raise RuntimeError(f)
    Path(out).write_text(json.dumps(dict(weighted=rows)))
    return rows

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('out')
    p.add_argument('files',nargs='+')
    p.add_argument('--fit',action='store_true')
    opt=p.parse_args()
    rows=prepare(opt.n,opt.files,opt.out)
    if opt.fit: combine(opt.n,HERE/f'certificates/d{opt.n}.json',rows)
