"""Optional numerical search for triples.json, no numerical values trusted."""
from itertools import combinations_with_replacement, permutations
from math import comb, factorial
from pathlib import Path
import json
import numpy as np
from scipy import sparse
import cvxpy as cp


def kernel(t,i,j,k):
    r=(i+j-k)//2
    def ff(x,n):
        return comb(x,n)*factorial(n)
    return sum((-1)**h*comb(t,h)*ff(r,t-h)*ff(28-i-j+r,t-h)*ff(i-r,h)*ff(j-r,h)
               for h in range(t+1))


def find():
    # Optimize at four dual words of weight 12.
    lengths=[0]+list(range(8,29,2))
    triples=[q for q in combinations_with_replacement(lengths,3)
             if sum(q)<=56 and sum(q)>=2*q[-1]]
    ix={t:i for i,q in enumerate(triples) for t in set(permutations(q))}
    def bc(i,j,k):
        return comb(k,(k+i-j)//2)*comb(28-k,(i+j-k)//2)
    S=32000
    adj=2*S/2**28
    pair=[max(1,comb(28,i)*adj) for i in range(29)]
    scale=np.array([max(1e-2,comb(28,i)*bc(j,k,i)*adj**2) if i else pair[j]
                    for i,j,k in triples])
    q=cp.Variable(len(triples))
    vec=cp.multiply(q,scale)
    a=[ix[0,j,j] for j in lengths]
    constraints=[q[0]==1,q>=0]
    for h in range(1,15):
        v=np.array([sum((-1)**k*comb(i,k)*comb(28-i,h-k) for k in range(h+1))
                    for i in lengths])
        if h==12:
            v-=4
        constraints.append((v/np.max(abs(v)))@vec[a]>=0)
    scales=[]
    for t in range(15):
        idx=[i for i in lengths if min(i,28-i)>=t]
        m=len(idx)
        D=np.zeros((m*m,len(triples)))
        norm=[(kernel(t,i,i,0)*pair[i])**.5*(pair[i]**.5 if t==0 else 1) for i in idx]
        for ii,i in enumerate(idx):
            for jj,j in enumerate(idx):
                for k in lengths:
                    if (i,j,k) in ix:
                        D[ii*m+jj,ix[i,j,k]]=kernel(t,i,j,k)/norm[ii]/norm[jj]
        scales.append(norm)
        constraints.append(cp.reshape(sparse.csr_matrix(D)@vec,(m,m),order='C')>>0)
    prob=cp.Problem(cp.Maximize(cp.sum(vec[a])/S+1.e-7*cp.sum(q)),constraints)
    prob.solve(solver="CLARABEL",max_iter=100,tol_gap_abs=1e-8,tol_feas=1e-8,max_threads=1)
    print(prob.status,prob.value*S,flush=True)
    b=10**22
    w=[round(S*z.dual_value*b*b/(comb(28,h)-4*(h==12)))
       for h,z in enumerate(constraints[2:16],1)]
    blocks=[]
    for con,h in zip(constraints[16:],scales):
        lam,U=np.linalg.eigh(con.dual_value)
        gram=np.sqrt(np.maximum(0,S*lam))[:,None]*U.T/np.array(h)
        blocks.append([[round(float(x)*b) for x in row] for row in gram])
    return dict(unit=b*b,weights=w,blocks=blocks)


if __name__=="__main__":
    Path(__file__).with_name("triples.json").write_text(json.dumps(find(),separators=(',',':'))+"\n")
