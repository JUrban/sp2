"""Consolidate verified rows and compare printed decimals to a35."""
from replay import read,instances,HERE
from decimal import Decimal
import csv,sys
D=Decimal
if not __debug__: raise RuntimeError("Enable assertions")
def compare(paths):
    rows=sum([read(path) for path in paths],[])
    rows.sort(key=lambda r:-int(r['dimension']))
    data=list(instances(rows))
    table=dict(data)
    assert len(table)==len(data)==max(table)-min(table)+1
    assert min(table)==4097
    baseline={int(r["dimension"]):D(r["upper"]) for r in read(HERE.parents[1]/"a35"/"results.csv")}
    assert all(0<D(y)<baseline[n] for n,y in table.items())
    print('strict',len(table),min(table),max(table),'blocks',len(rows))
    for pp in [None]+sorted(set(r["formula"] for r in rows)):
        nums=[(n,D(y)/baseline[n]) for n,y in instances([r for r in rows if not pp or r["formula"]==pp])]
        print(pp or 'total',len(nums),min(n for n,v in nums),max(n for n,v in nums),'max',max((v,n) for n,v in nums),'mean',sum(v for n,v in nums)/len(nums))
    for n in (4097,4200,4500,5000,6000,6400,7000,8000,8192,9000,10000,11000,12000,12288,13000):
        if n in table: print(n,table[n],baseline[n],D(table[n])/baseline[n])
    return rows,table

def save(rows,table):
    with open(HERE/'certificates.csv','w') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    with open(HERE/'bounds.csv','w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(['dimension','upper'])
        writer.writerows(sorted(table.items()))

if __name__=="__main__":
    rows,table=compare(sys.argv[1:] or [HERE/'certificates.csv'])
    if len(sys.argv)>1: save(rows,table)
    else:
        assert list(csv.reader(open(HERE/'bounds.csv')))[1:]==[[str(n),s] for n,s in sorted(table.items())]
