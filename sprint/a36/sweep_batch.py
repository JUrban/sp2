"""Propose graph supports. Check direct scalar bounds before writing."""
from common import graph_trial
from batch import *
from time import perf_counter,process_time

def candidate(n,count,choices):
    rate,x=graph_trial(n)
    if not x: raise ValueError(n)
    for formula in choices:
        try:
            result=list(values(*x,formula,count))
        except AssertionError: continue
        return form(*x,formula,[out(u) for dim,u in result])
    raise ValueError(n)

def run(lo,hi,filename,stride,choices):
    t=perf_counter(); c=process_time()
    with Path(filename).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(HEAD)
        for i,n in enumerate(range(hi,lo-1,-stride)):
            row=candidate(n,min(stride,n-lo+1),choices)
            w.writerow(row)
            f.flush()
            if i%10==0 or row[-2]!=choices[0]:
                print(n,row[-2],row[-1],round(perf_counter()-t,1),round(process_time()-c,1),flush=True)

if __name__=='__main__': run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),sys.argv[5:])
