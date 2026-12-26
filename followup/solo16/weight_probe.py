"""Explore the constraints on the inner weight with two contacts and general triangles."""
import numpy as np
from extension import setup
from pricing import load

def upper(case,D,n=81,start=0.):
    p,f,k,t=[case[j] for j in ('p','f','k','t')]
    x=np.linspace(0,1,n)
    g=1+(D-1)*x*x
    i,j=np.triu_indices(len(x))
    r,s=g[i],g[j]
    q=r**(-k); b=s**(-k)
    X=(r+s-D)/(2*np.sqrt(r*s))
    Y=(r+D-s)/(2*np.sqrt(r*D))
    Z=(s+D-r)/(2*np.sqrt(s*D))
    c=q*b*(p(X)-(1-.5*(q+b))*f(X))
    l=q*(p(Y)-(1-.5*q)*f(Y))+b*(p(Z)-(1-.5*b)*f(Z))
    u=.5*q*f(Y)+.5*b*f(Z)
    lim=(-l+np.sqrt(np.maximum(0,l*l-4*c*u)))/(2*u)
    j=lim.argmin()
    return lim[j],r[j],s[j],lim[0],max(c+start*l+start**2*u)

def show(row):
    w=setup(row)
    p,f,k,t=[w[j] for j in ('p','f','k','t')]
    print('case',t,k)
    for D in np.r_[1.001,1.005,1.01,1.02,1.04,1.075,np.arange(1.1,t,.03),t]:
        q=D**-k
        m,r,s,w0,val=upper(w,D,start=q)
        v=np.sqrt(D)*.5
        print('%.4f q %.6f L %.6f x%.3f hit %.4f,%.4f contact %.6f at-v %.3g/%.3g max %.3g'%(D,q,m,m/q,r,s,w0,p(v),f(v),val))

if __name__=='__main__':
    done=set()
    for r in load('composite.json')['caps']:
        tag=r['scale']
        if tag in done: continue
        done.add(tag)
        show(r)
