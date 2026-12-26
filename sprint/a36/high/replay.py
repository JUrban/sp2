"""Reproduce the angular and radial checks for every recorded strict inequality."""
from contract import HERE,unpack,values,process_time,A
from pathlib import Path
import csv,sys
if not __debug__: raise RuntimeError("Enable assertions")

def read(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream))

def instances(rows):
    for row in rows:
        n=int(row["dimension"])
        for d,y in enumerate(row["upper"].split()):
            yield n-d,y

def verify(rows):
    start=process_time()
    seen=set()
    for row in rows:
        args=unpack(row)
        uppers=row["upper"].split()
        count=len(uppers)
        assert count>0
        data=list(values(*args,row["formula"],row["slope"],count,int(row["stride"])))
        assert len(data)==count
        for i,((n,x),y) in enumerate(zip(data,uppers)):
            assert n==args[0]-i and n not in seen and 0<x<A(y)
            seen.add(n)
        print("PASS",args[0],args[0]-count+1,count,round(process_time()-start,1),flush=True)
    assert len(seen)==max(seen)-min(seen)+1
    print("TOTAL",len(seen),min(seen),max(seen))

if __name__=="__main__":
    verify(sum([read(path) for path in (sys.argv[1:] or [HERE/"certificates.csv"])],[]))
