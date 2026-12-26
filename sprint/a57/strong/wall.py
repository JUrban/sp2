"""Exploratory correction for the Airy wall."""
import numpy as np
from scipy.optimize import minimize
from ranges import cases
from enclose import R,data,I0

for rows in (cases[1],cases[3]):
    a,b,u,F,Z,U=data([R(str(x)) for x in rows[0]])
    x=np.array(u,float)
    c=np.array(F,float)/float(2*Z*I0*R("8.264")**3)
    print(x,c,c@x,c@(x*x))
    steps=500
    t=np.arange(.5,32*steps)/steps
    knots=np.array([0,.5,1.4,2,2.8,4,6,10,16,24,32])
    def f(v):
        def r(t):return np.interp(t,knots,np.r_[0,v,0],left=0,right=0)
        v0=r(t)
        energy=sum(y*np.sum(v0*(v0-r(t+h)-np.maximum(h-t,0))) for y,h in zip(c,x))*2/steps
        s=2*np.log1p(np.exp(-t/2)@v0/(4*steps))
        return energy+s
    res=minimize(f,np.zeros(len(knots)-2),method='BFGS')
    print(res.fun,res.x)
