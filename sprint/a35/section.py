"""Recheck a contiguous set of block records, including directed endpoints."""
from replay import *
import sys

def verify(path,first,last,saved,logstep=10):
    data=Path(path).read_text().splitlines()[first:last]
    assert data
    prev=None
    start=clock()
    with Path(saved).open("w") as out:
        for index,line in enumerate(data):
            row=json.loads(line)
            for n,value in (radial_blocks if "degree" in row else blocks).bounds(row,True):
                assert prev is None or n==prev+1
                prev=n
            print(line,file=out,flush=True)
            if (index+1)%logstep==0 or index==len(data)-1:
                print(path,first+index+1,prev,round(clock()-start,1),flush=True)
    print("verified",len(data),"through",prev,flush=True)

if __name__=="__main__":
    verify(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
