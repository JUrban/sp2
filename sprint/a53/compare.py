"""Cross-check table outputs and measure the improvement from scaled interpolation."""
from check import Path, csv, blocks, sys, D, sha256
from strong import baseline_values, values, ctx


def read(path):
    with path.open() as f:
        rows=list(csv.DictReader(f))
    out={int(r['dimension']):r['upper'] for r in rows}
    assert len(out)==len(rows)
    return out


def main():
    root=Path(__file__).resolve().parents[1]
    path=root/'lead/paths'
    graph=path/'blocks.csv'
    target=Path(sys.argv[1]) if len(sys.argv)>1 else path/'results.csv'
    table=read(target)
    overlap=read(root/'a06/certificates.csv')
    print('graph',sha256(graph.read_bytes()).hexdigest())
    print('target',sha256(target.read_bytes()).hexdigest())
    assert sorted(table)==list(range(2000,65537))
    ctx.prec=120
    last=1999
    best=(D(1),None)
    expected = sha256(b"dimension,upper\n")
    strict=0
    matches={"baseline","scaled"}
    before=[]
    after=[]
    with graph.open() as f:
        for row in csv.DictReader(f):
            baseline=dict(baseline_values(row))
            actual=dict(blocks.bounds(row,False))
            for n,_,strong in values(row):
                assert n==last+1
                last=n
                orig=blocks.output(baseline[n])
                x=blocks.output(strong)
                assert blocks.output(actual[n])==x
                expected.update(f"{n},{x}\n".encode())
                if orig!=table[n]: matches.discard("baseline")
                if x!=table[n]: matches.discard("scaled")
                assert matches, (n,orig,x,table[n])
                assert D(x)<=D(orig), (n,x,orig)
                if D(x)<D(orig):
                    strict+=1
                    best=min(best,(D(x)/D(orig),n))
                if n in overlap:
                    if D(orig)<D(overlap[n]): before.append(n)
                    if D(x)<D(overlap[n]): after.append(n)
    assert last==65536
    print('PASS',len(table),'identical',*sorted(matches),'strings')
    print('PASS scaled strings match current lead checker')
    print('expected scaled CSV',expected.hexdigest())
    print(strict,'strict scaled improvements, smallest scaled/baseline ratio and dimension',*best)
    print('wins vs a06 in overlap before and after',len(before),len(after))
    print('new wins',sorted(set(after)-set(before)))


if __name__=='__main__':
    main()
