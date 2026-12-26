"""Finite two-row exploration. No certificates."""
from trial import *
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh, spsolve
def graph(n,k,L,depth=7,slope=3,lower=65,include_rows=False,band=None,start=0):
 rows=[]
 for j in range(start,min(k,depth)+1):
  hi=round(L-slope*j)
  rows.extend([(i,j) for i in range(max(k,L-lower,hi-band if band else k),hi+1)])
 idx={a:l for l,a in enumerate(rows)}
 ids=np.arange(len(rows))
 i,j=np.array(rows,dtype=float).T
 def H(i,j):return (i-j+1)*(i+j+n-3)
 def up(i,j):return (i-k+1)*(i+k+n-2)*(i+n-3)/(H(i,j)*(2*i+n-2))
 def down(i,j):return (i-k)*(i+k+n-3)*(i+1)/(H(i,j)*(2*i+n-2))
 def upj(i,j):return (k-j)*(j+k+n-3)*(j+n-4)/(H(i,j)*(2*j+n-4))
 def downj(i,j):return j*(k-j+1)*(j+k+n-4)/(H(i,j)*(2*j+n-4))
 a=np.sqrt(up(i,j)*down(i+1,j))
 b=np.sqrt(upj(i,j)*downj(i,np.minimum(j+1,i)))
 I=[[],[]]; W=[]
 for delta,c in (((1,0),a),((0,1),b)):
  nxt=np.array([idx.get((x+delta[0],y+delta[1]),-1) for x,y in rows])
  m=nxt>=0
  I[0].extend(ids[m]); I[1].extend(nxt[m]); W.extend(c[m])
 A=coo_matrix((W,I),shape=(len(i),)*2).tocsr()
 D=dim(n,i)+dim(n-2,j)+np.log(H(i,j)/((i+1)*(i+n-3)))
 return (A+A.T,D,rows) if include_rows else (A+A.T,D)
def pp(n,k,L,depth=7,slope=3,lower=65):
 A,D=graph(n,k,L,depth,slope,lower)
 lam,v=eigsh(A, k=1,which='LA',v0=np.ones(len(D)),tol=1e-12)
 s=(float(lam[0])*(n+2)-2)/n
 if not 0<s<.99: return (np.inf,0)
 lp=2*logsumexp(.5*D+np.log(np.abs(v[:,0])))-dim(n-1,k)
 return ((n/2)*log((1-s)/2)+log(n/2)+lp-log1p(-max(0,2*s-1)**n),s)
if __name__=='__main__':
 with open('sprint/a06/certificates.csv') as f:
  b={int(r['dimension']):log(float(r['upper'].split('E')[0]))+log(10)*int(r['upper'].split('E')[1]) for r in csv.DictReader(f)}
 for n in (500,1000,1500,2000,3000,4096,6000,10000,50000):
  for k,L in [(round(n*x),round(n*y)) for x,y in [(.005,.102),(.009,.129),(.016,.16),(.025,.19),(.03,.24)]]:
   a=first(n,k,L)
   candidates=[(*pp(n,k,L,8,t),t) for t in (1.5,2,2.5,3,3.5,4,5,6)]
   w=min(candidates)
   print(n,k,L,w,'vs entry',round(w[0]-b.get(n,w[0]),6),'vs path',round(w[0]-a[0],6),-w[0]/n/log(2),flush=True)
