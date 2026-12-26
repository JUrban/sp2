"""Generate and validate strict weighted bounds with separate multipliers."""
from optimize import *

def generate(lo,hi,path):
    start=perf_counter()
    B=loadtable()
    with Path(path).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(('dimension','k','s','rows','multipliers','upper'))
        for n in range(lo,hi+1):
            k=max(1,round(.009*n-1.6))
            L=round(.079*n+5.52*k)
            best=0
            saved=None
            for z,h,m in [(0,0,2),(0,0,1),(1,5,1),(0,2,2),(1,7,2),(-1,-5,2),(-1,-3,1),(2,11,1)]:
                if k+z<1: continue
                try: row=trial(n,k+z,L+h,m)
                except AssertionError: continue
                if row is not None:
                    gain=float(A(row[-1]).log())-B[n]
                    if gain<best: best,saved=gain,row
                    if best<-.025 or best<0 and n<280: break
            if saved:
                w.writerow(saved)
                f.flush()
            if (n-lo)%20==0 or not saved:
                print(n,round(best,5),round(perf_counter()-start,1),flush=True)

if __name__=='__main__': generate(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
