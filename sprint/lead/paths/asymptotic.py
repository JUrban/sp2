"""Find useful two-row scale parameters for numerical exploration."""
from math import *
from scipy.optimize import minimize
def A(x):return x*(1+x)
def H(x):return (1+x)*log1p(x)-x*log(x) if x>0 else 0
def q(x):return sqrt(A(x))/(1+2*x)
def pars(x):
 a,b,c=x
 r=(A(a)-A(b))/(A(a)-A(c))
 return r*q(a),(1-r)*q(c)
def rate(x):
 a,b,c=x
 if not a>b>c>=0:return 100.
 s=2*sum(pars(x))
 return (log(2/(1-s))/2-H(a)-H(c)+H(b))/log(2)
if __name__=='__main__':
 for start in ([.16,.016,.001],[.3,.04,.0015],[.55,.085,.0025],[.8,.12,.005]):
  r=minimize(lambda x:-rate(x),start,method='Nelder-Mead',options={'xatol':1e-13})
  a,b,c=r.x
  print(r.x,-r.fun,2*sum(pars(r.x)),pars(r.x),log1p(1/c)/log1p(1/a))
