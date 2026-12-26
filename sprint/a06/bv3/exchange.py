"""BV3 factor repair using additional separating points from a09 and SpherePackings."""
from pathlib import Path
import numpy as np
import argparse, sys, time, subprocess, re, json, io
from strong_verifier import A09, HERE, ref
from certificate import triple_input
sys.path.append(str(A09/'strong'))
from export import export
import discover
discover.HERE=HERE
BV=discover.BV
from polish import pack,correct
import example
from reweight import reweight


def probes(name):
    exe=HERE/'work'/'sample'
    if not exe.exists():
        example.build_scanner(exe.parent)
    r=subprocess.run([exe,'--cert',name],capture_output=True,text=True)
    if r.returncode not in (0,4): raise RuntimeError(r.stdout+r.stderr)
    if not r.stdout.strip(): return np.empty((0,3))
    return np.unique(np.sort(np.loadtxt(io.StringIO(r.stdout),ndmin=2),axis=1),axis=0)


def solve(seed,out,tm=2e-7,pm=1e-5,steps=25,growth=0):
    st=time.time()
    data=np.load(seed)
    n,d,kmax=map(int,(data['n'],data['d'],data['kmax']))
    c=float(data['c'])
    b=BV(n,d,c,kmax,.001,tm,pm)
    tx,px,z=data['tx'],data['px'],data['z']
    # Extra normalization slack can prevent repeated oscillations between
    # pair and triple constraints when the initial matrix is underpriced.
    z*=(1+growth)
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
            np.savez(out,n=n,d=d,c=c,kmax=kmax,K=K,z=z,tx=tx,px=px)
            w=export(out+'.npz',out+'.json')
            Path(out+".tmp").write_text(triple_input(w))
            test=subprocess.run([HERE/"bv3","--cert",out+".tmp"],capture_output=True,text=True)
            print(test.stdout.strip(),flush=True)
            if test.returncode==0:
                q=reweight(w)
                Path(out+'.proof.json').write_text(json.dumps(q,separators=(',',':'))+'\n')
                return
            pt=re.search('at=\\(([^)]*)\\)',test.stdout)
            if not pt: raise RuntimeError(test.stderr)
            xx=np.fromstring(pt[1],sep=',')[None,:]
            sep=probes(out+'.tmp')
            if len(sep)>400:
                sep=sep[np.random.default_rng(it).choice(len(sep),400,replace=False)]
            xx=np.vstack([xx,sep])
            print('probes',len(xx),flush=True)
            add=b.locate(K,xx)
            tx=np.unique(np.vstack([tx,add,xx]),axis=0)
            T=b.vals(tx)
            tr=T@z
        A=np.vstack([T,P,-np.eye(len(z))[:2*d]])
        y=np.r_[tr+tm,pa+pm,-z[:2*d]]
        z,m,residual=correct(b,z,A,y)
        K=pack(b,z)
        print('active',m,'residual',residual,flush=True)
        np.savez(out,n=n,d=d,c=c,kmax=kmax,K=K,z=z,tx=tx,px=px)

    raise ValueError('exhausted factor repair budget')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('seed')
    p.add_argument('out')
    p.add_argument('--tm',type=float,default=5e-7)
    p.add_argument('--pm',type=float,default=1e-5)
    p.add_argument('--steps',type=int,default=25)
    p.add_argument('--growth',type=float,default=0.)
    solve(**vars(p.parse_args()))
