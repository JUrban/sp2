"""Rescale a feasible BV3 block and exploit a certified triple margin."""
from hybrid import *
from certificate import number,polynomial
from strong_verifier import triple
from export import encode
import copy

def rescale(row,t):
    new=copy.deepcopy(row)
    w=new['cap']
    h=1+2*number(w['b']['b01'])+number(w['b']['b11'])
    N=polynomial(w)[1]-1-number(w['b']['b00'])
    t=dyad(t)
    beta=dyad(1/math.sqrt(float((h-t)**2+4*t*N)))
    u=beta*t
    v=(beta*(h-t)-1)/2
    w['b']={'b11':encode(u),'b01':encode(v),'b00':encode(v*v/u+dyad(1e-18))}
    w['a']=[encode(beta*number(x)) for x in w['a']]
    for block in w['G']:
        block['entries']=[[encode(beta*number(x)) for x in r] for r in block['entries']]
    if 'joint' in row:
        new['joint']['scale']=str(Q(row['joint']['scale'])*beta)
    return new

def improve(row,margin,exe):
    w=row['cap']
    n=w['dim']
    if number(w['b']['b11'])>dyad(margin/3): return row
    raw=polynomial(w)[1]
    for frac in (.85,.5,.26,.1,.025):
        candidate=rescale(row,margin*frac/3)
        score=polynomial(candidate['cap'])[1]
        if score>=raw: continue
        try:
            triple(candidate['cap'],n,exe)
        except AssertionError:
            continue
        print(n,float.fromhex(w['s0_hex']),'saved',frac,float(raw-score),flush=True)
        return candidate
    return row

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source')
    p.add_argument('out')
    p.add_argument('--margin',type=float,default=1.4e-6)
    p.add_argument('--fit',action='store_true')
    opt=p.parse_args()
    w=json.loads(Path(opt.source).read_text())
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        exe.symlink_to(HERE/'bv3')
        rows=[improve(row,opt.margin,exe) for row in w['weighted']]
    Path(opt.out).write_text(json.dumps(dict(weighted=rows)))
    if opt.fit: combine(w['n'],opt.source,rows)
