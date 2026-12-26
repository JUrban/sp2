"""Find a certified integer power for each available spherical block."""
from hybrid import *
from certificate import polynomial

# From sprint/a19/bv3/weighted_fit.py at 1398b72.
def power_for(w):
    p=polynomial(w)[0]
    c=float.fromhex(w['s0_hex'])
    T=.5/(1-c)
    answer=1
    val=lambda x:float(p(dyad(x)))
    for t in np.linspace(1,T,25)[1:]:
        r=math.sqrt(t)
        for a,b in [(2*val(r/2),-val(1-t/2)),(val(1-.5/t),-2*val(.5/r))]:
            if a>b>0:
                answer=max(answer,math.ceil(math.log(a/b)/math.log(t)+1e-4))
    return answer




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
