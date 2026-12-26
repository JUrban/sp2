"""Warm-start a joint cyclic search, polish the Gram factors and test one hybrid."""
from warm import transfer
from pathlib import Path
import sys,subprocess,argparse

def run(n,seed,tag,c,scale,power=14,d=12,kmax=11,steps=28,margin=2.5e-6,reg=2e-5):
    transfer(seed,tag+'.warm',c)
    def launch(script,*args):
        path=tag+'.'+script+'.tmp'
        with open(path,'w') as stream:
            subprocess.run([sys.executable,'-B',script+'.py',*map(str,args)],stdout=stream,check=True)
        return Path(path).read_text()
    launch('discover',n,d,c,tag+'.raw','--weighted','--power',power,'--allow',scale,'--keep',4e-7,
           '--seed',tag+'.warm.npz','--tm',margin,'--stop',4e-5,'--steps',steps,'--reg',reg,'--kmax',kmax)
    text=launch('polish',tag+'.raw.npz',tag,'--tm',margin/2,'--steps',45)
    if 'PASS file' not in text: raise RuntimeError(tag+' not verified')
    print(launch('joint_fit',tag+'.json',scale,tag+'.cap.json','--fit')[-500:],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('seed')
    p.add_argument('tag')
    p.add_argument('c',type=float)
    p.add_argument('scale',type=float)
    for var,default in [('power',14),('d',12),('kmax',11),('steps',28),('margin',2.5e-6),('reg',2e-5)]:
        p.add_argument('--'+var,type=type(default),default=default)
    run(**vars(p.parse_args()))
