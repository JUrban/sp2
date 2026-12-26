"""Reproduce the numeric comparison after running strong_verifier.py."""
import csv
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
A09=HERE.parents[1]/'a09'
BOUNDS=HERE.parents[2]/'bounds'


def report(n):
    raw=(HERE/f'certificates/d{n}.json').read_bytes()
    w=json.loads(raw)
    value=Decimal(w['upper'])
    row=[n,w['upper']]
    for base in (A09,BOUNDS):
        old=json.loads((base/f'certificates/d{n}.json').read_bytes())['upper']
        assert value<Decimal(old)
        row.extend([old,f'{(1-value/Decimal(old))*10**6:.6f}'])
    row.append(' '.join(str(float.fromhex(c['s0_hex'])) for c in w['caps']))
    row.append(' '.join(str(c['d_bv']) for c in w['caps']))
    row.append(' '.join(map(str,w.get('powers',[0]*len(w['caps'])))))
    row.extend([w.get('correction',False),w.get('self_shift',0),w.get('tangent',1)])
    return row+[sha256(raw).hexdigest()]


if __name__=='__main__':
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['n','upper','a09_upper','a09_gain_ppm','bounds_upper','bounds_gain_ppm',
                     'cutoff_cosine','bv_degree','power','correction','self_shift','tangent','sha256'])
    for n in range(13,17):
        writer.writerow(report(n))
