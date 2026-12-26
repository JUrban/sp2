"""Refit an ordinary raw Gram record to weighted triangle constraints."""
import json,sys,argparse
from pathlib import Path
from strong_verifier import HERE,cap
from certificate import dyad,number
sys.path.insert(0,str(HERE.parents[1]/'a19/bv3'))
from export import encode
from shrink import Shrink
from reweight import optimize


def refit(source,dest,power):
    w=json.loads(Path(source).read_text())
    z=optimize(Shrink(w),1e-6,power=power)
    assert z[0]>0
    w['a']=[encode(dyad(v)) for v in z[1:]]
    s=dyad(z[0])
    def scale(v):
        return encode(s*number(v))
    w['b']={k:scale(v) for k,v in w['b'].items()}
    for block in w['G']:
        block['entries']=[[scale(v) for v in row] for row in block['entries']]
    cap(w,w['dim'],HERE/'bv3',power)
    Path(dest).write_text(json.dumps(w,separators=(',',':'))+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source')
    p.add_argument('dest')
    p.add_argument('power',type=int)
    refit(**vars(p.parse_args()))
