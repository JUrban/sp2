"""Optional numerical reconstruction of one of the four sets of D6 weights."""
import argparse
from itertools import product
import json
from pathlib import Path
import warnings

import numpy as np
from scipy.optimize import linprog
from scipy.special import eval_gegenbauer
from scipy.ndimage import maximum_filter

from signed import M, charges, here, layers, witness

cases = {'free77': (77,0,10), 'free78': (78,0,23),
         'first78': (78,91,13), 'both79': (79,136,22)}
cheb=np.polynomial.chebyshev.chebvander


def initial():
    data=json.loads((witness/'joint11.json').read_text())
    g=np.array(data['g'])/data['scale']
    r=data['r']/data['scale']
    return np.r_[np.ones(78),np.zeros(91+45+7),g,r]


def components():
    """Rank-one matrices of the first three families and full fourth blocks."""
    _,lists=layers()
    for j,layer in enumerate(lists):
        for i,m in enumerate(layer):
            if j==3:
                yield i,m
                continue
            for k in range(len(layer)-i):
                col=M([[m[v,k]] for v in range(13-i)])
                term=col*col.transpose()/m[k,k]
                m=m-term
                yield i,term
            assert not any(m.entries())


def triples(U):
    """Columns of symmetrized kernels evaluated at the sampled triples."""
    out=[]
    for shift in range(3):
        x,y,z=np.roll(U,shift,axis=1).T
        X,Y=cheb(x,12),cheb(y,12)
        H=[np.ones(len(x)),z-x*y]
        for j in range(1,12):
            H.append(((2*j+3)*(z-x*y)*H[-1]-j*(1-x*x)*(1-y*y)*H[-2])/(j+3))
        out.append(np.stack([np.sum((X[:,:13-i]@m)*Y[:,:13-i],axis=1)*H[i] for i,m in ms],axis=1))
    return sum(out)/3

def pairs(u):
    v=triples(np.stack([np.ones(len(u)),u,u],axis=1))
    k=np.arange(1,15)
    A=eval_gegenbauer(k,2,u[:,None])/eval_gegenbauer(k,2,1)
    return np.hstack([v,A,np.ones((len(u),1))])

def qcost(u):
    # The search uses the original prices, before the two negative-angle increases.
    v=np.full(u.shape,1e8)
    for l,r,q in charges:
        mask=(u>=float(l)) & (u<=float(r))
        v[mask]=np.minimum(v[mask],np.polynomial.polynomial.polyval(u[mask],[float(i) for i in q.coeffs()] or [0.]))
    return v

def contract(T,V):
    for j in range(3):T=np.tensordot(T,V,axes=(0,1))
    return T

def evaluate(T,V):
    a=V[:,0]@T.reshape(len(T),-1)
    return np.einsum('ijk,ij,ik->i',a.reshape(len(V),len(T),len(T)),V[:,1],V[:,2])

def basis(T,V):
    C=np.tensordot(T,V,axes=(1,1))
    return np.tensordot(C,V,axes=(1,1)).reshape(13,-1)

def transform_3d():
    nodes=np.cos(np.arange(13)*np.pi/12)
    vi=np.linalg.inv(cheb(nodes,12))
    samples=triples(np.array(list(product(nodes,repeat=3))))
    W=np.stack([contract(v.reshape(13,13,13),vi) for v in samples.T])
    nodes=np.cos(np.arange(25)*np.pi/24)
    P=(np.linalg.inv(cheb(nodes,24))@pairs(nodes)).T
    return W,P

def update(v):
    W=np.einsum('ijkl,i->jkl',H,v[:len(H)])
    p=v@P
    def value(U):
        x,y,z=U.T
        V=cheb(U,12)
        zero=(x<=.22)|(x+y+z<=1.19)
        E=evaluate(W,V)+(np.polynomial.chebyshev.chebval(U,p)-qcost(U)).sum(axis=1)/(n-2)
        E+=np.where(zero,evaluate(Li,V),-.31*(x>=.49))
        return E
    return W,p,value

def grid(v,N):
    """Collect peaks on sorted slices of the cube with nonnegative determinant."""
    z=np.unique(np.r_[[-1,-.91,-.87,.22,.220000001,.25,.3,.489999999,.49,.5,.51],np.linspace(-1,.51,N),np.linspace(-.91,-.88,19),np.linspace(-.74,-.70,23),np.linspace(-.53,-.49,13)])
    W,p,value=update(v)
    V=cheb(z,12)
    A,B=basis(W,V),basis(Li,V)
    pp=(np.polynomial.chebyshev.chebval(z,p)-qcost(z))/(n-2)
    y,r=z[None,:,None],z[None,None,:]
    peaks=[]
    for k in range(0,len(z),10):
        sl=slice(k,k+10)
        x=z[sl,None,None]
        h=(V[sl]@B).reshape(-1,len(z),len(z))
        h=np.where((x<=.22)|(x+y+r<=1.19),h,-.31*(x>=.49))
        E=(V[sl]@A).reshape(h.shape)+h
        E+=pp[sl,None,None]+pp[None,:,None]+pp[None,None,:]
        E[(x>y)|(y>r)|(1+2*x*y*r-x*x-y*y-r*r<-1e-12)]=-1e30
        mask=(E>=maximum_filter(E,size=3))&(E>-.03)
        I=np.stack(np.where(mask),axis=1)
        I[:,0]+=k
        peaks.append(z[I])
    return np.vstack(peaks),value


def border(value):
    """Also sample the surface of singular Gram matrices."""
    z=np.unique(np.r_[np.linspace(-1,.51,164),-.91,-.87,.22,.220000001,.25,.3,.49,.5,.51])
    y,z=np.meshgrid(z,z)
    x=y*z-np.sqrt((1-y*y)*(1-z*z))
    mask=(x<=y)&(y<=z)
    V=np.stack([x[mask],y[mask],z[mask]],axis=1)
    E=np.full(x.shape,-1e30)
    E[mask]=value(V)
    return V[((E>=maximum_filter(E,size=3))&(E>-.03))[mask]]

def ascent(U,value):
    """Refine the worst samples by coordinate ascent on the Gram domain."""
    shifts=np.r_[np.zeros((1,3)),np.eye(3),-np.eye(3)]
    for k in range(11):
        for j in range(2):
            V=U[:,None,:]+.012*2**(-k)*shifts
            V=np.sort(np.clip(V.reshape(-1,3),-1.,.51),axis=1)
            x,y,z=V.T
            x[:]=np.maximum(x,y*z-np.sqrt((1-y*y)*(1-z*z)))
            V.sort(axis=1)
            scores=value(V).reshape(len(U),7)
            U=V.reshape(len(U),7,3)[np.arange(len(U)),scores.argmax(axis=1)]
    return np.unique(U,axis=0)

def solve(U, bounds):
    """Maximize the gain before the final tolerance deduction."""
    x,y,z=U.T
    T=triples(U)
    R=pairs(U.ravel()).reshape(len(U),3,-1).sum(axis=1)/(n-2)
    R[:,:len(H)]+=T
    rhs=np.where((x<=.22)|(x+y+z<=1.19),-T[:,78:].sum(axis=1),.31*(x>=.49))+qcost(U).sum(axis=1)/(n-2)
    res=linprog(c,R,rhs,bounds=bounds,method='highs-ipm',options={'threads':1,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    if not res.success:raise ValueError(res.message)
    return res.x,U[res.ineqlin.marginals<-.00001]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case',choices=cases)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    if args.output.exists():
        parser.error('Choose a new file for the trial.')
    n,kneg,rounds=cases[args.case]
    ms=[(i,np.array(m.tolist(),float)) for i,m in components()]
    H,P=transform_3d()
    Li=H[78:].sum(axis=0)
    c=np.r_[np.sum(H,axis=(1,2,3))/6,np.full(14,.5),-(n-1)/2]
    # The threads setting is forwarded to HiGHS by SciPy.
    warnings.filterwarnings('ignore',message='Unrecognized options detected:')
    bounds=[(0,15)]*78+[(-1,4)]*kneg+[(0,4)]*(136-kneg)+[(0,3)]*7+[(0,2000)]*14+[(None,None)]
    w0=initial()
    print('base',-n*c@w0)
    U,value=grid(w0,153)
    U=ascent(U,value)
    r=np.linspace(.22,.51,27)
    W=np.array([(x,y,1.19000001-x-y) for x in r for y in r if x<=y<=1.19-x-y<=.51])
    T=np.array([[.395,.395,.40000001],[.39666667]*3,[.22,.46,.51],[.3,.4,.49000001],[.3,.39,.50000001]])
    U=np.vstack([U,W,T])
    print('base violations',len(U),value(U).max())
    for k in range(rounds):
        w,A=solve(U,bounds)
        V,value=grid(w,146)
        V=ascent(np.vstack([A,V,border(value)]),value)
        p=value(V)
        print('iteration',k,len(U),len(A),len(V),round(-n*c@w,6),p.max(),np.round(V[p.argmax()],6),flush=True)
        V=V[p>1e-5]
        if not len(V):break
        U=np.unique(np.vstack([U if k%4 else A,V]),axis=0)
    trial=[int(round(t*10**12)) for t in w]
    args.output.write_text(json.dumps(trial)+'\n')
    print('Same weights as the certificate',trial==json.loads((here/(args.case+'.json')).read_text()))
