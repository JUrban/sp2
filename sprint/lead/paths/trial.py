"""Exploration only. No directed arithmetic."""
import numpy as np
from math import *
from scipy.linalg import eigh_tridiagonal
from scipy.special import gammaln, logsumexp
from scipy.optimize import minimize_scalar
import csv
def dim(n,t):
 return np.log(1+2*t/(n-2))+gammaln(t+n-2)-gammaln(t+1)-gammaln(n-2)
def first(n,k,L):
 i=np.arange(k,L,dtype=float)
 e=(i-k+1)*(i+k+n-2)/np.sqrt((i+1)*(i+n-2)*(2*i+n-2)*(2*i+n))
 lam,v=eigh_tridiagonal(np.zeros(len(e)+1),e,select='i',select_range=(len(e),)*2)
 s=(float(lam[0])*(n+2)-2)/n
 if not 0<s<.99:return (np.inf,0,0)
 di=dim(n,np.arange(k,L+1,dtype=float))
 lp=2*logsumexp(.5*di+np.log(np.abs(v[:,0])))-dim(n-1,k)
 return ((n/2)*log((1-s)/2)+log(n/2)+lp-log1p(-max(0,2*s-1)**n), s,k)
def test(n,Lfactor=.06):
 best=(np.inf,0,0)
 for k in range(min(65,round(n*.03)+3)):
  a=round(n*Lfactor+2*n**.333)
  def obj(L):return first(n,k,max(k+2,round(L)))[0]
  r=minimize_scalar(obj,bounds=(max(k+2,a/2),5*a),method='bounded',options={'xatol':.5})
  L=round(r.x)
  vals=[(*first(n,k,g),g) for g in range(max(k+2,L-1),L+2)]
  best=min(best,*vals)
 return best
if __name__=='__main__':
 with open('sprint/a06/certificates.csv') as f:
  b={int(r['dimension']):log(float(r['upper'].split('E')[0]))+log(10)*int(r['upper'].split('E')[1]) for r in csv.DictReader(f)}
 for n in (100,200,300,500,700,1000,1500,2000,3000,4096,6000,10000,50000):
  win=test(n)
  print(n,win,win[0]-b.get(n,win[0]),-win[0]/n/log(2),flush=True)
