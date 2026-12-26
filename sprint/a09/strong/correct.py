"""Find feasible weights after retaining the rooted Gram diagonal."""
from certificate import dyad,polynomial,HERE
from power_triangle import corrected_sign
from pathlib import Path
import json,argparse
from math import sqrt

def hint(p,f,T,high):
    # The two isosceles boundary cases give cheap estimates.
    T=float(T)
    def val(h,x): return float(h(dyad(x)))
    candidate=1
    for i in range(1,81):
        t=1+(T-1)*(i/80)**1.5
        a=.5*sqrt(t)
        b=1-.5*t
        c=1-.5/t
        d=.5/sqrt(t)
        P,Q,R,S=(val(p,x) for x in (a,b,c,d))
        H,I,J=(val(f,x) for x in (a,c,d))
        for k in range(candidate,high+2):
            h=1-t**-k
            if (2*P-h*H+t**k*Q<=0 and R-h*I+t**k*(2*S-h*J)<=0):
                break
        candidate=k
    return candidate


def find(w,high,low=1):
    p,N,f=polynomial(w,return_diagonal=True)
    c=dyad(float.fromhex(w['s0_hex']))
    T=1/(2*(1-c))
    for k in range(max(low,hint(p,f,T,high)),high+1):
        try:
            corrected_sign(p,f,k,T)
        except AssertionError:
            continue
        print(w['dim'],float(c),float(N),k,flush=True)
        return dict(cap=w,power=k,variance=True,correction=True)
    raise RuntimeError((w['dim'],float(c),float(N)))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('out')
    p.add_argument('files',nargs='+')
    p.add_argument('--fit',action='store_true')
    p.add_argument('--high',type=int,default=34)
    opt=p.parse_args()
    rows=[]
    for path in opt.files:
        w=json.loads(Path(path).read_text())
        if 'dim' in w: caps=[w]
        elif 'weighted' in w: caps=[row['cap'] for row in w['weighted']]
        else: caps=w['caps']
        rows.extend(find(v,opt.high) for v in caps)
    Path(opt.out).write_text(json.dumps(dict(weighted=rows)))
    if opt.fit:
        from hybrid import combine
        combine(opt.n,HERE/f'certificates/d{opt.n}.json',rows)
