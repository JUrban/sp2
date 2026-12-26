"""Coarsen a near-active spherical mesh and transport its boundary samples."""
import sys
import numpy as np
def transfer(path,dest,c,grid=50):
    a=np.load(path)
    old=float(a['c'])
    t=a['tx']
    _,idx=np.unique(np.round(t*grid),axis=0,return_index=True)
    t=t[idx]
    if c!=old:
        q=np.arccos(c)/np.arccos(old)
        U=t[np.any(t>min(old,c)-.015,axis=1)]
        T=np.cos(q*np.arccos(U.clip(-1,old)))
        t=np.vstack([t[t.max(axis=1)<=c],T])
        det=1+2*np.prod(t,axis=1)-np.sum(t*t,axis=1)
        t=t[det>=-1e-10]
    p=a['px']
    _,idx=np.unique(np.round(p*grid),return_index=True)
    np.savez(dest,c=c,tx=t,px=p[idx])
    print('seed',path,len(t),len(idx),flush=True)
if __name__=='__main__':
    transfer(sys.argv[1],sys.argv[2],float(sys.argv[3]))
