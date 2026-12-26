"""Compare certified upper endpoints as exact decimal strings."""
from decimal import Decimal
from pathlib import Path
import csv
import json
import sys
import blocks
here=Path(__file__).parent

def prior():
    with (here/'../lead/paths/results.csv').open() as f:
        return {int(t['dimension']):Decimal(t['upper']) for t in csv.DictReader(f)}

def summarize(table,baseline):
    x={n:Decimal(d)/baseline[n] for n,d in table.items()}
    y=[n for n in x if x[n]>=1]
    print('compared',len(x),'from',min(x),'to',max(x),'improved',len(x)-len(y))
    print('misses',len(y), (min(y),max(y)) if y else '')
    for n in (3000,3500,4096,5000,6000,8192,10000,12000,14000,15000,16384,20000,22000,24576,32768,40000,49152,60000,65536):
        if n in table:print(n,table[n],baseline[n],f'{x[n]:.8f}')
    return y
if __name__=="__main__":
    baseline=prior()
    table=dict(blocks.stream(sys.argv[1] if len(sys.argv)>1 else here/'blocks.jsonl',False))
    misses=summarize(table,baseline)
    radial={}
    for rec in json.loads((here/'radial.json').read_text()):
        n=rec['args'][0]
        radial[n]=min(radial.get(n,Decimal('Infinity')),Decimal(rec['upper']))
    summarize(radial,baseline)
