import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'secant'))
from search import solver,geom,rhs,kernel
from cert import vertices,terms
V,X=np.array(vertices).T/1.e5
b,t,d=np.array(terms).T/1.e12
grid=np.linspace(0,.55,1001)
x=np.interp(grid,V,X)
J=kernel(grid,x,b,t)@d
R=rhs(grid,x,13.23)
def maxima(A):
 return grid[np.where((A>=np.roll(A,1))&(A>=np.roll(A,-1)))[0]]
if __name__=="__main__":
 print('tight',maxima(J-R))
 print('min',min(J),'min R',min(R))
 print('vertices  v x x-max rhs J')
 print(np.c_[V,X,geom(V),rhs(V,X,13.23),kernel(V,X,b,t)@d])
 for c in [13.23,13,12.8,12.6,12.3,12,11,10]:
  r,e=solver(grid,x,b,t,c)
  print(c,1+4*r[:,2].sum(),e,flush=True)
