"""Optional comparison with printed three-row radial-block endpoints."""
import csv
from decimal import Decimal
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
A35=HERE.parent/'a35'
sys.path.insert(0,str(A35))
from radial_blocks import stream
if not __debug__: raise RuntimeError("Enable assertions")

def main():
    with (HERE/'bounds.csv').open() as f:
        own={int(row['dimension']):Decimal(row['upper']) for row in csv.DictReader(f)}
    ratios={}
    for n,upper in stream(A35/'radial_blocks.jsonl',False):
        if n>4096: break
        assert own[n] < Decimal('0.704')*Decimal(upper)
        ratios[n]=own[n]/Decimal(upper)
    assert set(ratios)==set(range(3000,4097))
    print('PASS',len(ratios),'strict ratios below 0.704 on 3000 through 4096')
    for n in (3000,3500,4000,4096): print(n,own[n],f'{ratios[n]:.10f}')

if __name__=='__main__': main()
