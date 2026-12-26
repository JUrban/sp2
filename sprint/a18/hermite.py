"""Interpolate radial polynomials using displaced double-root constraints."""
import argparse
import json
import math
import time
from pathlib import Path
import numpy as np
from flint import arb, arb_mat, fmpq as Q, ctx
from fit import vector, rat
from check import HERE, previous, evaluate
from sprint.a18.search import upwards, DEST

def export(m,d,s):
    data=np.load(HERE/'work'/f'mesh{m}-{d}.npz')
    points=np.sort(data['points'][data['values']>-1e-6])
    assert len(points)*2+1==d
    path=HERE/f'pilot-{m}-{d}.json'
    path.write_text(json.dumps(dict(dimension=m,s0=s,points=points.tolist()),indent=2)+'\n')

def solve(n,points,s,epsilon=1e-15):
    degree=2*len(points)+1
    ctx.prec=320
    rows=[[(-1)**i for i in range(degree+1)]]
    rhs=[arb(1)]
    for t in np.r_[s,points]:
        u=abs(t)
        v=vector(n,degree,u)
        logw=(n/2-1)*math.log(u)-u/2-math.lgamma(n/2)-n/2*math.log(2)
        scale=arb(logw).exp()
        if t<0:
            v=[x*(-1)**i for i,x in enumerate(v)]
        rows.append([x*scale for x in v])
        damp=math.exp(-0.25*max(0,u-4*degree-1.3*n))
        rhs.append(arb(epsilon*damp*(-1 if t>0 else 1)))
        if t!=s:
            sign=-1 if t<0 else 1
            g=scale/arb(u)
            rows.append([arb(0)]+[i*(v[i]-sign*v[i-1])*g for i in range(1,degree+1)])
            rhs.append(arb(0))
    z=arb_mat(rows).solve(arb_mat([[v] for v in rhs]),algorithm="approx")
    grid=2**280
    coefficients=[Q((u.mid()*grid).floor().unique_fmpz(),grid) for u in z.entries()]
    return dict(dimension=n,s0=rat(s),C="0",amplitude="1",laguerre=list(map(str,coefficients)),
                physical_cuts=[rat(t) for t in sorted(points) if t>0],
                fourier_cuts=[rat(-t) for t in sorted(points,reverse=True) if t<0])

def generate(n,pilot,delta=.72,write=False,second=None):
    old=previous()[n]
    dest=DEST/f'd{n}.json'
    current=float(json.loads(dest.read_text())['density_upper']) if dest.exists() else float(old)
    diff=n-pilot['dimension']
    s=round(pilot['s0']+diff*delta,6)
    points=np.array(pilot['points'])
    if second is None:
        points+=np.sign(points)*diff*delta
    else:
        f=diff/(second["dimension"]-pilot["dimension"])
        points=points*(1-f)+np.array(second["points"])*f
        s=round(pilot["s0"]*(1-f)+second["s0"]*f,6)
    start=time.monotonic()
    try:
        witness=solve(n,points,s)
        z=list(map(Q,witness['laguerre']))
        est=float(sum(z)/(sum(z[::2])-sum(z[1::2])))*math.exp(n/2*math.log(s/8)-math.lgamma(1+n/2))
        elapsed=time.monotonic()-start
        print(n,'estimated ratio',est/float(old), 'time',round(elapsed,3),flush=True)
        if not 0<est<current:
            return
        value,_,rays,_=evaluate(witness)
        end=upwards(value)
        print('PASS',n,end,'ratio',est/float(old),'rays',rays,'time',round(time.monotonic()-start,3),flush=True)
        if write and float(end)<current:
            witness.update(density_upper=end,previous_upper=old)
            dest.write_text(json.dumps(witness,indent=2)+'\n')
    except Exception as error:
        print('FAIL',n,type(error),str(error)[:150],flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pilot',type=Path)
    parser.add_argument('dims',nargs='+',type=int)
    parser.add_argument('--second',type=Path)
    parser.add_argument('--delta',type=float,default=.72)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    pilot=json.loads(args.pilot.read_text())
    for n in args.dims:
        generate(n,pilot,args.delta,args.write,json.loads(args.second.read_text()) if args.second else None)
