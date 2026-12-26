"""Generate witnesses, saving only the rigorously verified prefix of each block."""
from contract import *
from common import graph_trial
from common import candidate
import csv

def shallow(n):
    k=round(.0176*n-10.5)
    L=round(.080*n+5.33*k)
    return candidate(n,k,L,round(4+.0018*n),3.54,round(27+.01*n),(3.5,4.4,5.5))

HEAD=['dimension','k','s','rows','formula','slope','stride','upper']
def generate(lo,hi,slope,stride,maxcount,target,filename,choices):
    T={int(r["dimension"]):A(r["upper"]) for r in csv.DictReader(open(HERE.parents[1]/"a35"/"results.csv"))}
    start=process_time()
    with Path(filename).open('w') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(HEAD)
        n=hi
        while n>=lo:
            f,x=(shallow if n>6400 else graph_trial)(n)
            _,k,s,ranges=x
            for formula in choices:
                bounds=[]
                ratios=[]
                count=min(n-lo+1,maxcount)
                try:
                    for m,y in values(*x,formula,slope,count,stride):
                        assert m==n-len(bounds)
                        z=out(y)
                        rat=float(A(z)/T[m])
                        if rat>target and (len(bounds)>20 or rat>.86): break
                        bounds.append(z)
                        ratios.append(rat)
                except AssertionError as e:
                    print('stopped',n,len(bounds),formula,e,flush=True)
                if len(bounds)>=min(count,8): break
            else: raise ValueError(n)
            print(n,len(bounds),formula,round(min(ratios),4),round(sum(ratios)/len(ratios),4),round(max(ratios),4),round(process_time()-start,1),flush=True)
            writer.writerow([n,k,str(s),'|'.join(f'{j}:{a}:{b}' for j,a,b in ranges),formula,slope,stride,' '.join(bounds)])
            stream.flush()
            n-=len(bounds)

if __name__=='__main__': generate(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),int(sys.argv[5]),float(sys.argv[6]),sys.argv[7],sys.argv[8:])
