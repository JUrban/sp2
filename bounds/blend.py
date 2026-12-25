"""Numerical witness repair by reducing the cap or mixing matrices. Replay with C11."""
import json,sys
from fractions import Fraction as Q
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from subprocess import run
from inputs import HERE

work=HERE.parent/'scratch'
def mix(a,b,x):
    if isinstance(a,list) and isinstance(a[0],str):
        value=lambda u:sum(Q(float.fromhex(z)) for z in u)
        y=value(a)*(1-x)+value(b)*x
        f=float(y)
        return [f.hex(),float(y-f).hex()]
    return [mix(c,d,x) for c,d in zip(a,b)]
def test(params):
    n,name1,name2,q,cap=params
    def load(name):
        return json.loads((work/f'rejected-{n}{name}.json').read_text())
    a=load(name1)
    if q:
        b=load(name2)
        assert a['dim']==b['dim']==n and a['d_bv']==b['d_bv']
        for k,r in a['b'].items():a['b'][k]=mix(r,b['b'][k],q)
        a['a']=mix(a['a'],b['a'],q)
        for g,l in zip(a['G'],b['G']):g['entries']=mix(g['entries'],l['entries'],q)
    a['s0_hex']=cap.hex()
    a['s0_decimal']=cap
    file=work/f'mix{n}_{name1}_{name2}_{float(q)}_{cap}.json'
    file.write_text(json.dumps(a)+'\n')
    p=run([work/'checkcap','--cert',file],capture_output=True,text=True)
    file.with_suffix('.log').write_text(p.stdout+p.stderr)
    print(file.name,p.returncode,(p.stdout+p.stderr)[-118:].strip(),flush=True)
if __name__=='__main__':
    entries=[(36,name,'',0,cap) for name,cap in [('',.50047),('b',.5004),('c',.5002),('d',.5003),('e',.50045)]]
    entries+=[(47,a,b,Q(1,2),cap) for a,b,cap in [('','b',.50026),('','c',.50031),('','d',.5004),('c','d',.50032),('b','c',.50025),('b','d',.50026)]]
    with ThreadPoolExecutor(6) as pool:list(pool.map(test,entries))
