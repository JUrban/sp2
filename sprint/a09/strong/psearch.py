"""Numerical search for a wider BV3 basis supporting power weights."""
import sys,subprocess
from pathlib import Path
from warm import transfer

def run(n,d,c,tag,seed,power=0,steps=35,margin=3e-6):
    transfer(seed,tag+'.warm',c)
    def launch(script,*args):
        path=tag+'.'+script+'.tmp'
        with open(path,'w') as stream:
            subprocess.run([sys.executable,'-B',script+'.py',*map(str,args)],stdout=stream,check=True)
        return Path(path).read_text()
    launch('discover',n,d,c,tag+'.raw','--weighted','--power',power,'--keep',4e-7,'--seed',tag+'.warm.npz','--tm',margin,'--stop',4e-5,'--steps',steps)
    text=launch('polish',tag+'.raw.npz',tag,'--tm',margin/2,'--steps',60)
    if 'PASS file' not in text: raise RuntimeError(tag+' not verified')
    print(launch('make_power',n,tag+'.cap.json',tag+'.json')[-300:],flush=True)

if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),sys.argv[4],sys.argv[5],int(sys.argv[6]) if len(sys.argv)>6 else 0)
