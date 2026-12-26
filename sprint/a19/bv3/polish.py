"""Refine a numerical PSD solution by linearized least-norm projections."""
import argparse, sys, time, subprocess, re
from pathlib import Path
import numpy as np
from discover import BV,HERE
from export import export,check_pair,encode
from certificate import dyad
from certificate import triple_input

RESEARCH=HERE.parents[2]/'external/alexlegeartis_SpherePackings/research'
sys.path.insert(0,str(RESEARCH/'nested_counts_37_20261225/discovery'))
from example import piv

def pack(b,z):
    K=[]
    for sl,C,i,j,off in b.blocks:
        M=np.zeros_like(C)
        M[i,j]=M[j,i]=z[sl]*off
        K.append((C@M@C.T).ravel())
    return np.concatenate(K)

def correct(b,z,A,y,reg=1e-10):
    # Optimize increments of Gram factors rather than matrix entries.
    lr=[]
    t=2*b.d
    ga=np.sqrt(z[:t]+1e-6)
    J=[A[:,:t]*ga]
    for sl,C,i,j,off in b.blocks:
        M=np.zeros_like(C)
        M[i,j]=M[j,i]=z[sl]*off
        v,U=np.linalg.eigh(M)
        L=U*np.sqrt(v.clip(min=1e-14))
        lr.append(L)
        T=np.empty((len(A),len(C),len(C)))
        T[:,i,j]=T[:,j,i]=A[:,sl]*off
        J.append(2*(T@L).reshape(len(A),-1))
    J=np.concatenate(J,axis=1)
    w=np.linalg.norm(J,axis=1).clip(min=1e-14)
    y=y/w; J/=w[:,None]
    idx=np.argsort(y)[-1100:]
    z0=z.copy()
    for _ in range(3):
        F=J[idx]
        S=F@F.T
        S.flat[::len(S)+1]+=reg
        x=piv(S,y[idx])
        change=x@F
        residual=y-J@change
        ok=residual.max()<max(y.max()*1e-3,1e-12)
        if ok:break
        idx=np.unique(np.r_[idx[x>0],np.argsort(residual)[-600:]])
    z=z0.copy()
    z[:t]=(z[:t]-change[:t]*ga).clip(min=0)
    for (sl,C,i,j,off),L in zip(b.blocks,lr):
        R=L-change[t:t+L.size].reshape(L.shape); t+=L.size
        z[sl]=(R@R.T)[i,j]/off
    return z,len(idx),np.max(residual)

def solve(seed,out,tm=2e-7,pm=1e-5,steps=25):
    st=time.time()
    data=np.load(seed)
    n,d,kmax=map(int,(data['n'],data['d'],data['kmax']))
    c=float(data['c'])
    b=BV(n,d,c,kmax,.001,tm,pm,bool(data.get("weighted",False)),power=int(data.get("power",0)))
    tx,px,z=data['tx'],data['px'],data['z']
    K=pack(b,z)
    for it in range(steps):
        new=b.peaks(K,z,190)
        tx=np.unique(np.vstack([tx,new]),axis=0)
        v=b.eval_pair@z+1
        idx=np.where((v[1:-1]>=v[:-2])&(v[1:-1]>=v[2:])&(v[1:-1]>-5e-4))[0]+1
        x=b.pgrid[idx]+.00025*(v[idx-1]-v[idx+1])/(v[idx-1]+v[idx+1]-2*v[idx])
        px=np.unique(np.r_[px,x])
        T=b.vals(tx); P=np.vstack([b.pair(px),b.cyc()])
        tr=T@z; pa=P@z+1
        print(n,it,len(tx),len(px),'objective',round(b.q@z+1,6),'max',tr.max(),pa.max(),'time',round(time.time()-st,1),flush=True)
        if tr.max()<-tm*.1 and pa.max()<-pm*.1:
            np.savez(out,power=b.power,weighted=b.weighted,n=n,d=d,c=c,kmax=kmax,K=K,z=z,tx=tx,px=px)
            w=export(out+'.npz',out+'.json')
            b.check(w)
            # Test a stricter 3D condition to leave margin for the later B scaling.
            check=w
            if b.weighted and it<steps-4:
                # Close to the iteration limit prioritize a valid initial witness.
                slack=.98 if it<steps-9 else .52
                check=dict(w,b=dict(w['b'],b11=encode(dyad(tm*slack/3))))
            Path(out+".tmp").write_text(triple_input(check))
            test=subprocess.run([HERE/"bv3","--cert",out+".tmp"],capture_output=True,text=True)
            print(test.stdout.strip(),flush=True)
            if test.returncode==0:break
            pt=re.search('at=\\(([^)]*)\\)',test.stdout)
            if not pt: raise RuntimeError(test.stderr)
            xx=np.fromstring(pt[1],sep=',')[None,:]
            add=b.locate(K,xx,1.02)
            tx=np.unique(np.vstack([tx,add,xx]),axis=0)
            T=b.vals(tx)
            tr=T@z
        A=np.vstack([T,P,-np.eye(len(z))[:2*d]])
        y=np.r_[tr+tm,pa+pm,-z[:2*d]]
        z,m,residual=correct(b,z,A,y)
        K=pack(b,z)
        print('active',m,'residual',residual,flush=True)
        np.savez(out,power=b.power,weighted=b.weighted,n=n,d=d,c=c,kmax=kmax,K=K,z=z,tx=tx,px=px)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('seed')
    p.add_argument('out')
    p.add_argument('--tm',type=float,default=5e-7)
    p.add_argument('--pm',type=float,default=1e-5)
    p.add_argument('--steps',type=int,default=25)
    solve(**vars(p.parse_args()))
