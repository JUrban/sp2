"""Exploratory LP for upper angular costs of two-color overlaps."""
from math import *
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
def lower(h,g,parity=False):
 if h==0:return g or 2
 if not g:return h
 if h==g and h==.25:return 1 if parity else None
 return min(1 if parity and h==g else 3,max(2.5-h-g,h+g-2,.5 if h==g else .25))
def gap(x,y,c):return acos(max(-1,min(1,(x*x+y*y-c)/2/x/y)))
def cost(D,x,u):
 p=acos(min(1,x/(2*D)))
 if u>=p:return 0
 return D*D*(p-u)-x*x/4*(tan(p)-tan(u))
def main(D=.625,n=5,integ=None,detail=False,beta=None,kill=1.118):
 classes=[]
 for h in [.5,.75,1,1.25,1.5,1.75]:
  if h>=4*D*D:continue
  for x in np.linspace(sqrt(h),2*D,n,endpoint=False):classes.append((h,x))
 if integ:classes += [(0,x) for x in np.linspace(integ,2*D,n,endpoint=False)]
 N=len(classes)
 L=[];R=[]
 def add(lst,b):
  L.append(lst)
  R.append(b)
 if beta is None:beta=D*D-1/pi
 for i,(h,x) in enumerate(classes):
  for j,(g,y) in enumerate(classes[:i+1]):
   c=lower(h,g)
   if c is not None and c<=1 and h<=1 and g<=1 and max(x,y)<kill:add([(i,1),(j,1)],gap(x,y,c))
   add([(i+N,1),(j+N,1)],gap(x,y,lower(h,g,True)))
  if h<=1 and x<kill:
   for u in np.linspace(0,acos(x/(2*D)),24):
    slope=-D**2+x*x/4/(cos(u)**2)
    add([(i,slope),(i+N,-beta),(2*N,-1)],u*slope-cost(D,x,u))
  else:
   add([(i+N,-beta),(2*N,-1)],-cost(D,x,0))
 A=lil_matrix((len(L),2*N+1))
 for row,ls in enumerate(L):
  for j,z in ls:A[row,j]+=z
 ans=linprog(np.r_[np.zeros(2*N),1],A_ub=A.tocsr(),b_ub=R,bounds=[(0,None)]*(2*N)+[(None,None)],method='highs')
 print(D,n,integ,beta,kill,ans.fun)
 if detail:
  for i,(h,x) in enumerate(classes):
   u,v=ans.x[i],ans.x[i+N]
   print(h,round(x,3),round(u,3),round(v,3),round(cost(D,x,u)-v*beta,5))
if __name__=='__main__':
 for D in [.58,.59,.6,.605,.61,.615,.625,.635,.65,.675,.70,sqrt(.5)]:
  main(D,8)
  main(D,8,1.13)
  main(D,8,1.05)
