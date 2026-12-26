"""Discover then repair a shifted Chebyshev BV3 polynomial at a wider cutoff."""
import argparse,time
from pathlib import Path
import numpy as np
from exchange import solve, BV, discover, HERE


def wide(n,c,out,d=12,kmax=6,seed=None,steps=17,stop=.0006,tm=3e-8,repair=32,growth=0.):
    (HERE/'work').mkdir(exist_ok=True)
    discover.start=time.time()
    b=BV(n,d,c,kmax,.001,tm,2e-5)
    if seed:
        w=np.load(seed)
        tx=w['tx']
        tx=tx[np.all(tx<=c+1e-10,axis=1)]
        if len(tx)>1500:
            tx=tx[np.random.default_rng(42).choice(len(tx),1500,replace=False)]
        seed=out+'.sample.npz'
        np.savez(seed,tx=tx,px=w['px'])
    b.run(out+'.start',seed,steps,stop)
    solve(out+'.start.npz',out,tm=tm,steps=repair,growth=growth)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('c',type=float)
    p.add_argument('out')
    p.add_argument('--d',type=int,default=12)
    p.add_argument('--kmax',type=int,default=6)
    p.add_argument('--steps',type=int,default=17)
    p.add_argument('--stop',type=float,default=.0006)
    p.add_argument('--tm',type=float,default=3e-8)
    p.add_argument('--repair',type=int,default=32)
    p.add_argument('--seed')
    p.add_argument('--growth',type=float,default=0.)
    wide(**vars(p.parse_args()))
