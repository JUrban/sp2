"""Refit the harmonics and radial polynomial with existing and new cutoffs."""
from pathlib import Path
import sys
import json
HERE = Path(__file__).resolve().parent
A06 = HERE.parents[1] / "a06" / "bv3"
A19 = HERE.parents[1] / "a19" / "bv3"
sys.path[:0] = [str(A06), str(A19)]
import strong_verifier as sv
import weighted_fit as wf
from certificate import Q, dyad, number, polynomial
from shrink import Shrink
from export import encode

wf.HERE=HERE

def previous(n):
    w=json.loads((A06/f'certificates/d{n}.json').read_text())
    sources = sv.bases(n)
    for h,k in zip(w['caps'],w.get('powers',[0]*len(w['caps']))):
        if "source" not in h:
            continue
        assert k == 0
        c = json.loads(sources[h['source']].read_text())
        _, N = polynomial(dict(c,a=[]))
        m = 1 + Q(h['scale'])*(N-1) + sum(map(Q,h['harmonics']))
        T=1/(2*(1-dyad(float.fromhex(c['s0_hex']))))
        yield T,Q((10**6*m).ceil(),10**6),k,h

def weighted(path,k=1):
    w=json.loads(Path(path).read_text())
    n=w['dim']
    m=Shrink(w)
    z=m.solve(m.c,power=k)
    assert z[0]>0
    q=dict(w,a=[encode(dyad(x)) for x in z[1:]])
    scalar=dyad(z[0])
    for g in q['G']:
        g['entries']=[[encode(scalar*number(e)) for e in row] for row in g['entries']]
    q['b']={k:encode(scalar*number(v)) for k,v in q['b'].items()}

    print('candidate',n,m.c,k,flush=True)
    for j in range(k,k+5):
        try:
            T,N=sv.cap(q,n,HERE/'bv3',j)
            return T,N,j,q
        except AssertionError as e:
            if str(e)!='triangle coefficients':raise
    raise AssertionError('no power found')

def main(n,paths):
    if not (HERE / 'bv3').exists():
        sv.compile_checker(HERE / 'bv3')
    rows=list(previous(n))
    for path in paths:
        name,_,power=path.partition('@')
        t=weighted(name,int(power or '1'))
        assert t[3]['dim']==n
        rows.append(t)
    rows.sort(key=lambda t:t[:3])
    print([(float(t),float(m),k) for t,m,k,h in rows],flush=True)
    wf.promote(n,rows)

if __name__=='__main__':
    main(int(sys.argv[1]),sys.argv[2:])
