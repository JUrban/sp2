"""Recheck one certificate family, the full table, or its assembly."""
from argparse import ArgumentParser
from decimal import Decimal
from pathlib import Path
from time import perf_counter as clock
from collections import Counter
import csv
import json
import audit
import blocks
import radial_blocks
import radial
import check
import vectors
from compare import prior,summarize
if not __debug__:
    raise RuntimeError("Enable assertions")
HERE=Path(__file__).resolve().parent
SOURCES=("blocks","radial_blocks","radial","witnesses")

def read(path):
    if path.suffix==".jsonl":return [json.loads(t) for t in path.read_text().splitlines()]
    return json.loads(path.read_text())

def solve(source,verify=True,*,regenerate=False):
    start=clock()
    if source in ("blocks","radial_blocks"):
        module=blocks if source=="blocks" else radial_blocks
        records=read(HERE/(source+".jsonl"))
        prev=None
        for index,row in enumerate(records,1):
            vector=vectors.read(source,row) if verify and not regenerate else None
            for n,x in module.bounds(row,verify,vector=vector):
                assert prev is None or n==prev+1
                prev=n
                yield n,blocks.output(x) if module is blocks else x
            if verify and (index%25==0 or index==len(records)):
                print(source,index,"of",len(records),"through",prev,round(clock()-start,1),"seconds",flush=True)
    else:
        module=check if source=="witnesses" else radial
        records=read(HERE/(source+".json"))
        if verify:module.replay(records,load=None if regenerate else lambda row:vectors.read(source,row))
        for row in records:yield row["args"][0],row["upper"]
    print("verified" if verify else "read",source,len(records),flush=True)

def assemble(sources,verify=True,*,regenerate=False):
    best={}
    for source in sources:
        for n,value in solve(source,verify,regenerate=regenerate):
            if n not in best or Decimal(value)<Decimal(best[n][0]):best[n]=value,source
    return dict(sorted(best.items()))

def dimension(n,*,regenerate=False):
    """Check only the certificate used for one printed endpoint."""
    if not 3000<=n<=65536:raise ValueError("dimension must be in [3000,65536]")
    with (HERE/"results.csv").open() as f:
        rows=[r for r in csv.DictReader(f) if int(r["dimension"])==n]
    assert len(rows)==1
    source=rows[0]["source"]
    upper=rows[0]["upper"]
    assert source in SOURCES
    if source in ("blocks","radial_blocks"):
        module=blocks if source=="blocks" else radial_blocks
        records=read(HERE/(source+".jsonl"))
        row,=[r for r in records if r["lo"]<=n<=r["hi"]]
        vector=None if regenerate else vectors.read(source,row)
        value=dict(module.bounds(row,True,vector=vector))[n]
        if module is blocks:value=blocks.output(value)
        assert value==upper
    else:
        module=check if source=="witnesses" else radial
        records=read(HERE/(source+".json"))
        row,=[r for r in records if r["args"][0]==n and r["upper"]==upper]
        module.replay([row],load=None if regenerate else lambda rec:vectors.read(source,rec))
    assert 0<Decimal(upper)<1
    print("verified",n,upper,source)

def main():
    parser=ArgumentParser()
    parser.add_argument("--only",choices=SOURCES+("audit",),help="replay just the named family")
    parser.add_argument("--assemble",action="store_true",help="read saved values without replay")
    parser.add_argument("--regenerate",action="store_true",help="regenerate the integer vectors by numerical optimization")
    parser.add_argument("--write",action="store_true",help="write the merged CSV")
    parser.add_argument("--dimension",type=int,help="check the chosen certificate for one dimension")
    options=parser.parse_args()
    if options.dimension is not None:
        assert not options.only and not options.assemble and not options.write
        dimension(options.dimension,regenerate=options.regenerate)
        return
    if options.only:
        assert not options.assemble and not options.write
        if options.only=="audit":
            audit.formulas()
            audit.gamma()
        else:
            table=assemble([options.only],regenerate=options.regenerate)
            summarize({n:r[0] for n,r in table.items()},prior())
        return
    if not options.assemble:
        audit.formulas()
        audit.gamma()
    table=assemble(SOURCES,not options.assemble,regenerate=options.regenerate)
    assert list(table)==list(range(3000,65537))
    print("selected",dict(Counter(source for _,source in table.values())))
    baseline=prior()
    missing=summarize({n:r[0] for n,r in table.items()},baseline)
    assert not missing
    assert all(Decimal(upper)*44 < baseline[n]*25 for n,(upper,_) in table.items())
    print("strict factor above 1.76 throughout")
    rows=[["dimension","upper","source"]]+[[str(n),*row] for n,row in table.items()]
    if options.write:
        with (HERE/"results.csv").open("w") as f:csv.writer(f,lineterminator="\n").writerows(rows)
    with (HERE/"results.csv").open() as f:
        assert list(csv.reader(f))==rows
    print("assembly passed" if options.assemble else "replay passed",len(table),"dimensions")

if __name__=="__main__":main()
