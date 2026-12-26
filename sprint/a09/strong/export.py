"""Write BV3 blocks in the dyadic Gegenbauer representation of the C checker."""
from certificate import dyad,gegen,approx,P,Q,X,check_pair
from flint import fmpq_mat as M
import numpy as np
import json,sys
from pathlib import Path

def encode(v):
    a=approx(v)
    return [a.hex(),approx(v-dyad(a)).hex()]
def export(path,dest,guard=2e-14,basis=None):
    seed=np.load(path)
    n,d,kmax=map(int,(seed['n'],seed['d'],seed['kmax']))
    c=float(seed['c'])
    K=seed['K']
    a=[encode(dyad(x)) for x in seed['z'][:2*d]]
    b=dict(b00=encode(dyad(1e-14)),b01=encode(Q(0)),b11=encode(dyad(1e-14)))
    G=[]
    y=(2*X+1-dyad(c))/(1+dyad(c))
    T=[P([1]),y]
    for _ in range(1,d):
        T.append(2*y*T[-1]-T[-2])
    for k in range(d+1):
        m=d-k+1
        H=gegen(n+2*k,m-1)
        U=M([[h[j] for j in range(m)] for h in H])
        V=M([[h[j] for j in range(m)] for h in T[:m]])
        A=V*U.inv()
        L=M(m,m)
        if k<=kmax and basis is not None:
            sl,C,i,j,off=basis.blocks[k]
            U=np.empty_like(C)
            U[i,j]=U[j,i]=seed['z'][sl]*off
            Z=M([[dyad(a) for a in row] for row in C])
            L=M([[dyad(a) for a in row] for row in U])
            for i in range(m):
                L[i,i]+=dyad(guard)
            L=Z*L*Z.transpose()
        else:
            if k<=kmax:
                S=K[:m*m].reshape(m,m)
                K=K[m*m:]
                for i in range(m):
                    for j in range(m):
                        L[i,j]=(dyad(S[i,j])+dyad(S[j,i]))/2
            for i in range(m):
                L[i,i]+=dyad(guard)
        B=A.transpose()*L*A
        G.append(dict(k=k,order=m,entries=[[encode(B[i,j]) for j in range(m)] for i in range(m)]))
    w=dict(format="bv3_exact_certificate_v1",dim=n,d_bv=d,s0_hex=c.hex(),b=b,a=a,G=G)
    Path(dest).write_text(json.dumps(w,separators=(',',':'))+'\n')
    return w

if __name__=="__main__":
    w=export(*sys.argv[1:3])
    check_pair(w)
