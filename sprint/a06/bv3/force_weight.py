"""Retain the complete weighted Gram fit when a scaled harmonic LP drops it."""
import argparse
import json
from pathlib import Path
import sys
import math
from tempfile import TemporaryDirectory
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'a19/bv3'))
import weighted_fit as fit
from certificate import number
from strong_verifier import compile_checker

# Keep outputs separate from the a19 searches.
fit.HERE=HERE


def adjust(m,z,r):
    """Use the target-objective exchange suggested by a05."""
    obj=m.obj.copy()
    x=z@obj
    for _ in range(6):
        m.obj[0]=obj[0]-r*x*(x-1)
        try:
            proposal=m.solve(.5)
        finally:
            m.obj[:]=obj
        if proposal[0]<=1e-8:
            break
        t=r*proposal[0]
        u=proposal@obj
        updated=2*u/(1-t+math.sqrt((1-t)**2+4*t*u))
        z=proposal
        if abs(updated-x)<1e-7:
            break
        x=updated
    return z


def forced(n,path,c,margin,frac,adjusted=False):
    m=fit.Shrink(json.loads(Path(path).read_text()))
    assert m.n==n and c<=m.c
    z=np.r_[1.,[float(number(x)) for x in m.w['a']]]
    if adjusted:
        z=adjust(m,z,margin*frac/3)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        if (HERE/'bv3').exists():
            exe.symlink_to(HERE/'bv3')
        else:
            compile_checker(exe)
        for fraction in (frac,.96,.8,.5,.1,.001):
            t=margin*fraction*z[0]/3
            w=fit.candidate(m,c,z,t)
            k=fit.power_for(w)
            for _ in range(5):
                try:
                    T,N=fit.cap(w,n,exe,k)
                except AssertionError as e:
                    print('retry',n,c,fraction,k,str(e)[-200:],flush=True)
                    if str(e)=='triangle coefficients':
                        k+=1
                        continue
                    break
                print('weighted proof',n,c,k,N,flush=True)
                fit.promote(n,[(T,N,k,w)])
                return
    raise RuntimeError('No valid weighted proof')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int)
    p.add_argument('path')
    p.add_argument('c',type=float)
    p.add_argument('--margin',type=float,default=5e-6)
    p.add_argument('--frac',type=float,default=.973)
    p.add_argument('--adjusted',action='store_true')
    forced(**vars(p.parse_args()))
