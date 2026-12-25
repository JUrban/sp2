"""Reallocate the b block while preserving its Schur product. Always replay separately."""
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
def rescale(source,target,r):
    data=json.loads(Path(source).read_text())
    block=data['b']
    def read(name):
        return sum(Q(float.fromhex(z)) for z in block[name])
    def pair(y):
        f=float(y)
        return [f.hex(),float(y-f).hex()]
    block['b11']=pair(read('b11')*(1-r))
    block['b00']=pair(read('b00')*(1+Q(1,10**18))/(1-r))
    assert read('b00')*read('b11')>read('b01')**2
    Path(target).write_text(json.dumps(data,indent=1)+'\n')

if __name__=='__main__':
    rescale(*sys.argv[1:3],Q(sys.argv[3]))
