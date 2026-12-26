"""Quick replay of selected serialized witnesses in the grouped table."""
from batch import A, values, unpack, out, HERE
from collections import Counter
import csv
if not __debug__: raise RuntimeError("Enable assertions")

def run():
    rows=list(csv.DictReader((HERE/'batches.csv').open()))
    kinds=Counter(r['formula'] for r in rows)
    print('Witness counts',dict(kinds),flush=True)
    chosen={0,len(rows)-1}
    for kind in kinds:
        indices=[i for i,r in enumerate(rows) if r['formula']==kind]
        chosen.update((indices[0],indices[-1]))
    for n in (1351,1400,1500,1750,2000,2250,2500,2698,2699,2750,3000,3250,3500,3750,4000,4096):
        chosen.add(next(i for i,row in enumerate(rows) if 0<=int(row['dimension'])-n<len(row['upper'].split())))
    count=0
    for i in sorted(chosen):
        row=rows[i]
        upper=row['upper'].split()
        result=list(values(*unpack(row),row['formula'],len(upper)))
        assert upper==[out(v) for n,v in result]
        assert all(0<v<A(u) for (n,v),u in zip(result,upper))
        count+=len(result)
        print('PASS',result[0][0],result[-1][0],row['formula'],upper[0],flush=True)
    print('PASS',len(chosen),'witnesses,',count,'dimensions')

if __name__=='__main__': run()
