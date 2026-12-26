"""Full, independent angular and radial triple signs for Li's D5 certificate."""
from collections import Counter
from math import isqrt
from triplepoly import root_tensor, scale, split, upper, polynomial_sign
from triplevolume import *

def necessary(c,d):
    # Smallest possible first radius, rounded down.
    if c<=d/4:
        return Q(2)
    q = 4+(c*c-1)*d*d
    assert q>0
    return c*d+Q(isqrt(int(2**80*q)),2**40)

def norm_check(bottom,top,j,goal,stats):
    stats['angle_trials']+=1
    spent = 0
    def visit(lo,hi):
        nonlocal spent
        spent+=1
        stats['radial']+=1
        if spent>100:
            return False
        low = list(lo)
        weights = [0,0,0]
        for (i,k),t in zip(edges,bottom):
            if alpha(hi[i],hi[k])<t:
                return True
            low[i]=max(low[i],necessary(t,hi[k]))
            low[k]=max(low[k],necessary(t,hi[i]))
        if acceptable(top,tuple(low),goal):
            return True
        for (i,k),t in zip(edges,bottom):
            if alpha(low[i],low[k])<t:
                weights[i]+=1
                weights[k]+=1
        if not any(weights):
            return False
        axis = max(range(3),key=lambda i:(hi[i]-low[i])*weights[i])
        m = (hi[axis]+low[axis])/2
        if m-low[axis]<Q(1,2**32):
            return False
        low = tuple(low)
        return (visit(low,hi[:axis]+(m,)+hi[axis+1:]) and
                visit(low[:axis]+(m,)+low[axis+1:],hi))
    for k in range(3 if j else 1):
        lo = tuple(ends[j] if i==k else Q(2) for i in range(3))
        if not visit(lo,(ends[j+1],)*3):
            return False
    return True

def geometric_sign(j):
    bound = upper(j)
    threshold = (4+ends[j])**2/(8*radius**2)-Q(3,2)
    zero = 2/radius**2-1
    root = (Q(1,8),Q(7,8))
    stats = Counter()
    def visit(C,b,depth=0):
        stats['nodes']+=1
        if stats['nodes']%20000==0:
            print(stats,depth,b,flush=True)
        assert depth<114,(depth,b,C.max())
        a,A = b[0]
        d,D = b[1]
        e,E = b[2]
        lo = (max(a,zero),max(a,d,zero),max(a,d,e,zero))
        hi = (min(A,D,E,bound),min(D,E,bound),min(E,bound))
        if any(x>y for x,y in zip(lo,hi)) or sum(hi)<=threshold:
            stats['pruned']+=1
            return
        val = int(C.max())
        if val<0 and norm_check(lo,hi,j,arb(Q(-val,scale)),stats):
            stats['passed']+=1
            return
        axis = depth%3
        l,h = b[axis]
        m = (l+h)/2
        for U,part in zip(split(C,axis),[(l,m),(m,h)]):
            visit(U,b[:axis]+(part,)+b[axis+1:],depth+1)
    visit(root_tensor(j,*root),(root,)*3)
    print('geometric sign',j,stats,flush=True)
    print('Hermite cache',hermite_bound.cache_info(),flush=True)

if __name__=='__main__':
    for j in range(3):
        polynomial_sign(j)
        geometric_sign(j)
