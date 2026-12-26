"""Generate and fit a family of independently optimized shell blocks."""
from joint import joint
from radial import run,data,floats,F
import sys,time,argparse

def trial(n,j,m,benefit,extra,**kwargs):
    t=time.time()
    r=joint(n,j,benefit=benefit,m=m,extra=extra,**kwargs)
    c=floats(r['gegenbauer']); c0=floats(data(n)[0]['gegenbauer'])
    print(n,j,'benefit',benefit,'l0',round(float(F(r['between'][0])),4),'b',round(sum(floats(r['long']))/sum(c),2),'cost',round((sum(c)/sum(c0)-1)*1e6,4),'time',round(time.time()-t,2),flush=True)
    run(n,j,m,r)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dims',type=int,nargs='+')
    p.add_argument('-j',type=int,default=29)
    p.add_argument('-m',type=float,default=.025)
    p.add_argument('--benefit',type=float,default=.001)
    p.add_argument('--extra',type=int,default=3)
    p.add_argument('--length',type=float,default=0)
    args=vars(p.parse_args())
    for n in args.pop('dims'):
        try:
            trial(n,**args)
        except Exception as e: print(n,repr(e),flush=True)
