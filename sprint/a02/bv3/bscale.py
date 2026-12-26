"""Refine the two-by-two multiplier against the actual C11 triple margin."""
from poolopt import *

def adjusted(w,t):
    # Formula from a09/strong/upgrade.py
    r=copy.deepcopy(w)
    h=1+2*number(w['b']['b01'])+number(w['b']['b11'])
    N=polynomial(w)[1]-1-number(w['b']['b00'])
    t=dyad(t)
    beta=dyad(1/math.sqrt(approx((h-t)**2+4*t*N)))
    u=beta*t
    v=(beta*(h-t)-1)/2
    r['b']={'b11':encode(u),'b01':encode(v),'b00':encode(v*v/u+dyad(1e-18))}
    r['a']=[encode(beta*number(x)) for x in w['a']]
    for block in r['G']:
        block['entries']=[[encode(beta*number(x)) for x in row] for row in block['entries']]
    return r

def maximize(w,exe):
    l=approx(number(w['b']['b11']))
    base=l
    best=w
    u=max(5.2e-6,1.4*l)
    for _ in range(10):
        t=(l+u)/2
        r=adjusted(w,t)
        try:
            triple_check(r,w['dim'],exe)
            best=r;l=t
        except AssertionError:u=t
    print('margin',w['dim'],float.fromhex(w['s0_hex']),base,l,'gain',approx(polynomial(w)[1]-polynomial(best)[1]),flush=True)
    return best

def improve(n):
    w=ref.read(HERE/f'joint/d{n}.json')
    rows=w['pooled']
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        if (HERE/"bv3").exists(): exe.symlink_to(HERE/"bv3")
        else: compile_checker(exe)
        caps=[maximize(r['cap'],exe) for r in rows]
    m=optimize(caps,[r['power'] for r in rows],masses=[float(F(r['mass'])) for r in rows],h0=float(F(w['amplitude'])),d=127,margin=3e-9,guard=.07,mixed_band=w.get('mixed_band',False))
    dest=HERE/'work'
    dest.mkdir(exist_ok=True)
    (dest/f'bscale{n}.json').write_text(json.dumps(m))
    promote(m)

if __name__=='__main__':
    for n in sys.argv[1:]:
        improve(int(n))
