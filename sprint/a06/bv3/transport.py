"""Refit high-degree Calistra Gram factors under cyclic pair constraints."""
import argparse, sys, json, time, subprocess, ctypes as ct
from pathlib import Path
from hashlib import sha256
import numpy as np
from strong_verifier import HERE, ref
from certificate import check_pair, triple_input
sys.path.insert(0,str(ref.proof.HERE/'discovery'))
import example as e
base_export=e.export


def initialize(n,tm):
    record=next(r for r in ref.read(ref.HERE/'seeds.json') if r['dimension']==n)
    path=HERE.parents[2]/'external/calistra-labs_calistra-math-proofs'/record['seed']
    raw=path.read_bytes()
    assert sha256(raw).hexdigest()==record['sha256']
    e.d=json.loads(raw)
    e.dim,e.deg=n,e.d['d_bv']
    def number(q):
        return sum(map(float.fromhex,q))
    e.a=np.array(list(map(number,e.d['a'])))
    e.b00,e.b01,e.b11=map(number,e.d['b'].values())
    e.L=e.factors()
    ratio=e.origin(e.L)/18e6
    e.tmargin,e.slack=tm,ratio**.5
    e.batch=True
    directory=HERE/'work'
    directory.mkdir(exist_ok=True)
    e.scanner=directory/'sample'
    if not e.scanner.exists():
        e.scanner=e.build_scanner(directory)
    lib=directory/f'grad{n}.so'
    if not lib.exists():
        subprocess.run(['c++','-O3','-march=native','-ffast-math','-shared','-fPIC',
                        f'-DDIM={n}',f'-DDEG={e.deg}',e.HERE/'grad.cpp','-o',lib],check=True)
    e.fun=ct.CDLL(str(lib)).evaluate
    e.fun.argtypes=[ct.c_void_p]*3
    e.fun.restype=ct.c_double


def dyadic_export(f,c,dest):
    base_export(f,c,dest)
    raw=json.loads(Path(dest).read_bytes())
    w={k:raw[k] for k in ('dim','d_bv','s0_hex','b','a','G')}
    w['format']='bv3_exact_certificate_v1'
    def hx(q):
        return [float.fromhex(x).hex() for x in q]
    w['b']={k:hx(v) for k,v in w['b'].items()}
    w['a']=list(map(hx,w['a']))
    for block in w['G']:
        block['entries']=[list(map(hx,row)) for row in block['entries']]
    Path(dest).write_text(json.dumps(w,separators=(',',':'))+'\n')
    return w


def scanner_export(f,c,dest):
    w=dyadic_export(f,c,dest)
    Path(dest).write_text(triple_input(w))
e.export=scanner_export

def cyc(c):
    T=.5/(1-c)
    s=np.sqrt(T)
    return np.array([1-T/2,s/2,s/2,c,.5/s,.5/s])


def values(tx,px,c,L,grad=False):
    v=e.dat(tx,np.r_[px,cyc(c)],L,grad=grad)
    def reduce(x):
        return np.concatenate([x[:-6],x[-6:].reshape((2,3)+x.shape[1:]).mean(axis=1)])
    return tuple(map(reduce,v)) if grad else reduce(v)


def solve(n,c,frac,out,tm=2e-8,steps=80,pm=1.5e-5,reg=1e-10,seed=None,free=False):
    global cyc
    if free:
        # Only optimize on [-1,1/2]. The separate power refit must still
        # verify the entire weighted triangle domain.
        cyc=lambda cap:np.full(6,.5)
    start=time.time()
    initialize(n,tm)
    print(n,c,frac,'origin',e.origin(e.L),'margin',tm,flush=True)
    tx,px=e.grid(c,20)
    px=np.linspace(-1,.5,4201)
    f=e.flat(e.L)
    if seed:
        w=np.load(seed)
        f=w['f']
        tx=np.vstack([tx,w['tx']])
    B=e.newbasis(c,np.linspace(-1,c,240),1)
    tn=e.calc(tx,B)
    pn=e.calc(np.c_[px,px,np.ones(len(px))],B)
    aid=pid=np.array([],int)
    for it in range(steps):
        L=e.unpack(f)
        y=values(tx,px,c,L)
        T,P=y[:len(tx)],y[len(tx):]
        print(it,'max',T.max(),P.max(),sum(y>0),'obj',e.origin(L),'time',round(time.time()-start,1),flush=True)
        if P.max()>1 and it>3:
            raise RuntimeError("projection diverged")
        if (T.max()<-tm*.1 and P.max()<-pm*.1) or it%12==11:
            probes=e.oracle(c,f,out)
            print('oracle',len(probes),round(time.time()-start,1),flush=True)
            if len(probes)<100 and P.max()<-pm*.1:
                w=dyadic_export(f,c,out+'.json')
                Path(out+'.tmp').write_text(triple_input(w))
                r=subprocess.run([HERE/'bv3','--cert',out+'.tmp'],text=True,capture_output=True)
                print(r.stdout.strip(),flush=True)
                if r.returncode==0:
                    if free: return
                    from reweight import reweight
                    best=reweight(w)
                    Path(out+'.proof.json').write_text(json.dumps(best,separators=(',',':'))+'\n')
                    print('finished',time.time()-start,flush=True)
                    return
                if not len(probes): raise RuntimeError(r.stderr)
            if len(probes):
                if len(probes)>500:
                    probes=probes[np.random.default_rng(it).choice(len(probes),500,replace=False)]
                peaks=e.locate(probes,f,c)
                print('peaks',len(peaks),flush=True)
                ext=np.vstack([probes,peaks])
                tn=np.r_[tn,e.calc(ext,B)]
                tx=np.vstack([tx,ext])
                T=np.r_[T,e.dat(ext,np.array([]),L,False)]
        width=tm+2e-8*np.minimum(tn,1e2)
        ids=np.unique(np.r_[aid,np.argsort((T+width)/tn)[-490:]])
        pids=np.unique(np.r_[pid,np.arange(0,len(px),46),np.argsort((P[:-2]+pm)/pn)[-80:]])
        v,J=values(tx[ids],px[pids],c,L,True)
        v+=np.r_[width[ids],np.full(len(pids)+2,pm)]
        raw,dx,num,worst=e.project(v,J,B,f,reg,frac,e.slack)
        aid=ids[raw[raw<len(ids)]]
        pid=pids[raw[(raw>=len(ids))&(raw<len(ids)+len(pids))]-len(ids)]
        f-=dx
        np.savez(out,f=f,tx=tx[ids],px=px[pids])
    raise RuntimeError('step limit reached')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('c',type=float)
    p.add_argument('frac',type=float)
    p.add_argument('out')
    p.add_argument('--tm',type=float,default=2e-8)
    p.add_argument('--steps',type=int,default=80)
    p.add_argument('--pm',type=float,default=1.5e-5)
    p.add_argument('--reg',type=float,default=1e-10)
    p.add_argument('--seed')
    p.add_argument('--free', action='store_true')
    solve(**vars(p.parse_args()))
