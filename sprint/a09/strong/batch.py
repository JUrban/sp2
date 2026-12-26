"""One numerical search from an existing mesh, followed by sign polishing."""
import subprocess,sys
from pathlib import Path
from warm import transfer

def fit(n,d,c,out,seed,steps=34,margin=1e-6,cut=2e-5,tm=3e-7):
    out=Path(out)
    out.parent.mkdir(exist_ok=True,parents=True)
    tag=str(out)
    src=tag+'.warm'
    transfer(seed,src,c)
    def run(script,*args):
        path=tag+'.'+script+'.tmp'
        with open(path,'w') as stream:
            subprocess.run([sys.executable,script+'.py',*map(str,args)],stdout=stream,check=True)
        return Path(path).read_text()
    raw=tag+'.raw'
    run('discover',n,d,c,raw,'--seed',src+'.npz','--tm',margin,'--stop',cut,'--steps',steps)
    text=run('polish',raw+'.npz',out,'--tm',tm,'--steps',55)
    if 'PASS file' not in text: raise ValueError(f'No proof for {out}')
    print(tag,'proved',text.split('endpoint ')[-1].split(' boxes')[0],flush=True)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int)
    parser.add_argument('d',type=int)
    parser.add_argument('c',type=float)
    parser.add_argument('out')
    parser.add_argument('seed')
    parser.add_argument('--steps',type=int,default=34)
    parser.add_argument('--margin',type=float,default=1e-6)
    parser.add_argument('--cut',type=float,default=2e-5)
    parser.add_argument('--tm',type=float,default=3e-7)
    fit(**vars(parser.parse_args()))
