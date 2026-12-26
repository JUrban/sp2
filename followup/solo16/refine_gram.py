"""Repair projected Gram factors and export stable dyadics for replay.

This is a numerical generator. Only replay on the exported dyadics proves
anything. The zeroth block uses an exact endpoint interpolation constraint.
"""
import json
import re
import subprocess
import time
from pathlib import Path
import numpy as np
from exchange import Exchange, HERE, BVPATH
from certificate import dyad, number, positive, gegen, polynomial, approx, P,Q,X,triple_input
from export import encode,M
from polish import pack,correct

def export(b,z,t=1e-12,guard=2e-13,scaled=True):
    n,d,c=b.n,b.d,b.c
    y=(2*X+1-dyad(c))/(1+dyad(c))
    T=[P([1]),y]
    for _ in range(1,d):T.append(2*y*T[-1]-T[-2])
    if scaled:
        N=z[:2*d].sum()+900*z[2*d]
        scale=dyad(1/np.sqrt((1-t)**2+4*t*N))
    else:scale=Q(1)
    u=scale*dyad(t)
    v=(scale-1-u)/2
    B=dict(b00=encode(v*v/u+dyad(1e-15)),b01=encode(v),b11=encode(u))
    G=[]
    for k in range(d+1):
        m=d-k+1
        H=gegen(n+2*k,m-1)
        U=M([[h[j] for j in range(m)] for h in H])
        V=M([[h[j] for j in range(m)] for h in T[:m]])
        A=V*U.inv()
        L=M(m,m)
        if k<=b.kmax:
            sl,C,i,j,off=b.blocks[k]
            mat=z[sl]*off
            for r,s,value in zip(i,j,mat,strict=True):
                r,s=int(r),int(s)
                L[r,s]=L[s,r]=dyad(value)
            C0=M([list(map(dyad,row)) for row in C])
            if not k:
                # The upper row/column of L alone sets both F(1,x,x)
                # and F(1,1,1). Restore the interpolation identity exactly.
                for j in range(m):
                    C0[m-1,j]=((30 if j==0 else 0)-sum(T[i](1)*C0[i,j] for i in range(m-1)))/T[-1](1)
            A=C0.transpose()*A
        for j in range(m): L[j,j]+=dyad(guard)
        Gk=A.transpose()*L*A
        G.append(dict(k=k,order=m,entries=[[encode(scale*Gk[i,j]) for j in range(m)] for i in range(m)]))
    a=[encode(scale*dyad(x)) for x in z[:2*d]]
    return dict(format='bv3_exact_certificate_v1',dim=n,d_bv=d,s0_hex=c.hex(),b=B,a=a,G=G)

def c_check(w,exe,file):
    file=Path(file)
    file.write_text(triple_input(w))
    try:
        proc=subprocess.run([exe,'--cert',file],capture_output=True,text=True)
    finally:file.unlink(missing_ok=True)
    log=proc.stdout+'\n'+proc.stderr
    if proc.returncode==0 and 'C11_INDEPENDENT_CHECK PASS' in log:
        print('C11 PASS',next(l.strip() for l in log.splitlines() if '3d_domain' in l),flush=True)
        return True,None
    print('C11 fail',log[-540:],flush=True)
    pt=re.search('at=\\(([^)]*)\\)',log)
    return False,np.fromstring(pt[1],sep=',')[None,:] if pt else None

def prepare(data,lam,tm,pm,prices):
    c=float(data['c'])
    d,kmax,k=map(int,[data['d'],data['kmax'],data['power']])
    if lam is None:lam=float(data['lam'])
    if tm is None:tm=float(data['tm'])
    return Exchange(16,d,c,kmax,.001,tm,pm,True,power=k).configure(lam,prices,450.)

def refine(path,out,lam=None,tm=None,pm=1e-5,steps=25,prices=None,loss=.945,relax=.008,dense=0,exe=None):
    start=time.time()
    data=np.load(path)
    b=prepare(data,lam,tm,pm,prices)
    tx,px,z=data['tx'],data['px'],data['z']
    if exe is None:exe=BVPATH/'bv3'
    active=tx
    for it in range(steps):
        K=pack(b,z)
        if dense:
            import cartesian
            new=cartesian.locate(b,K,points=dense)
            if it<2 or it%4==3:
                new=np.vstack([new,b.peaks(K,z,220)])
        else:
            new=b.peaks(K,z,220)
        tx=np.unique(np.vstack([tx,new]),axis=0)
        x,m=b.pair_peaks(z)
        px=np.unique(np.r_[px,x])
        tr=b.scan(K,tx)
        V,B=b.constraints(px)
        err=V@z-B-relax
        print('step',it,len(tx),len(px),'N',round(z[:2*b.d].sum()+900*z[2*b.d]+1,6),
                'max',max(tr),max(err),m,'time',round(time.time()-start,1),flush=True)
        np.savez(out,power=b.power,weighted=True,n=b.n,d=b.d,c=b.c,kmax=b.kmax,K=K,z=z,tx=tx,px=px,
                 lam=b.lam,tm=b.tm,pm=b.pm)
        if max(tr)<-loss*b.tm and max(err)<pm*.95 and m<relax-pm*.02:
            for g in [2e-13,1e-12,1e-11]:
                w=export(b,z,b.tm*loss/3,g)
                NN=polynomial(w)[1]
                print('export N',approx(NN),'guard',g,'triple margin',loss*b.tm,flush=True)
                ok,test=c_check(w,exe,str(out)+'.tmp')
                if ok:
                    Path(str(out)+'.json').write_text(json.dumps(w,separators=(',',':'))+'\n')
                    return w
                if test is not None:break
            if test is None:raise ValueError("matrix or unrelated pair test failed")
            add=b.locate(K,test,1.02)
            tx=np.unique(np.vstack([tx,add,test]),axis=0)
            tr=b.scan(K,tx)
        # Keep the nearly active constraints, checking the others at every step.
        idx=np.argsort(tr)[-2200:]
        idx=np.unique(np.r_[idx,np.flatnonzero(tr>-b.tm*1.1)])
        A=np.vstack([b.vals(tx[idx]),V,-np.eye(len(z))[:2*b.d]])
        y=np.r_[tr[idx]+b.tm,err,-z[:2*b.d]]
        z,m,residual=correct(b,z,A,y,reg=1e-11)
        print('repair',m,residual,flush=True)
    raise ValueError('iteration limit')

if __name__=="__main__":
    import argparse
    from tempfile import TemporaryDirectory
    from strong_verifier import compile_checker
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path')
    p.add_argument('out')
    p.add_argument('--lam',type=float)
    p.add_argument('--tm',type=float)
    p.add_argument('--pm',type=float,default=1e-5)
    p.add_argument('--steps',type=int,default=25)
    p.add_argument('--prices',default=str(HERE/'mid-fine.json'))
    p.add_argument('--relax',type=float,default=.008)
    p.add_argument('--dense',type=int,default=0)
    p.add_argument('--loss',type=float,default=.945)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        refine(**vars(p.parse_args()),exe=exe)
