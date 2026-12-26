"""Store three-row graph witnesses as integer data without the optimizer."""
from pathlib import Path
import itertools
import json
import lzma

if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parent
SOURCES = ("blocks","radial_blocks","radial","witnesses")


def path(source,row):
    ident = row["args"][:1 if source.endswith("blocks") else 3]
    return HERE/"vectors"/source/("-".join(map(str,ident))+".xz")


def encode(v):
    """Runs with fixed last two coordinates and consecutive first coordinate."""
    runs=[]
    last=None
    for i,j,h in sorted(v,key=lambda x:(x[2],x[1],x[0])):
        x=v[i,j,h]
        if last!=(i-1,j,h):
            terms=[]
            runs.append([i,j,h,terms])
        terms.append(x)
        last=i,j,h
    for *_,r in runs:
        for _ in range(3):
            r[1:]=[b-a for a,b in zip(r,r[1:])]
    return runs


def decode(runs):
    v={}
    for i,j,h,terms in runs:
        for _ in range(3):
            terms=list(itertools.accumulate(terms))
        for index,x in enumerate(terms,i):
            assert (index,j,h) not in v and type(x) is int
            v[index,j,h]=x
    return v


def read(source,row):
    with lzma.open(path(source,row),"rb") as f:
        n,k,m,p,*maps=json.load(f)
    assert row["args"][:3]==[n,k,m] and type(p) is int
    values=tuple(decode(runs) for runs in maps)
    if source in ("blocks","witnesses"):
        v,=values
        return v
    v,w,b=values
    return p,v,w,b


def generate(source,row):
    args=row["args"]
    if source in ("blocks","witnesses"):
        import check
        return 0,[check.propose(args)]
    from propose_radial import propose
    p,v,w,b=propose(args,row["a"],row["batch"],row["degree"])
    return p,[v,w,b]


def export(source,row):
    p,maps=generate(source,row)
    dst=path(source,row)
    dst.parent.mkdir(exist_ok=True,parents=True)
    data=row["args"][:3]+[p]+[encode(v) for v in maps]
    packed=lzma.compress(json.dumps(data,separators=(',',':')).encode(),preset=1)
    dst.write_bytes(packed)
    assert read(source,row)==(maps[0] if len(maps)==1 else (p,*maps))
    return len(packed),sum(map(len,maps))


if __name__=="__main__":
    from argparse import ArgumentParser
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--export",required=True,choices=SOURCES)
    parser.add_argument("--part",default=0,type=int)
    parser.add_argument("--parts",default=1,type=int)
    args=parser.parse_args()
    source=args.export
    assert 0<=args.part<args.parts
    if source.endswith("blocks"):
        records=list(map(json.loads,(HERE/(source+".jsonl")).read_text().splitlines()))
    else:
        records=json.loads((HERE/(source+".json")).read_text())
    assert len({path(source,row) for row in records})==len(records)
    size=entries=0
    for i,row in enumerate(records):
        if i%args.parts!=args.part:continue
        s,n=export(source,row)
        size+=s
        entries+=n
        print(source,i,row['args'][0],s,n,size,entries,flush=True)
