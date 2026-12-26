"""Enumerate candidate shared-axis patterns within a single four-dimensional block."""
from collections import Counter
from itertools import combinations
from functools import lru_cache

SCALE=450
COST={'X':648,'O':600,'D':550,'R':375,'P':180,'H':900}

def g(n):
    return n*n//4

def subsets(n):
    return [s for s in range(1,2**n-1) if s.bit_count()>=2]

@lru_cache(None)
def hadamard_classes(n):
    if n==0:
        return ((),)
    out=[]
    for c in hadamard_classes(n-1):
        for p in range(max(c,default=-1)+2):
            if c.count(p)<3:
                out.append(c+(p,))
    return tuple(out)

def frames(sizes, include_H=False):
    n=len(sizes)
    edges=list(combinations(range(n),2))
    choices=subsets(n)
    vertices={x:[i for i in range(n) if x>>i&1] for x in choices}
    indices={x:[p for p,(i,j) in enumerate(edges)
                   if i in vertices[x] and j in vertices[x]] for x in choices}
    bonuses={x:g(sum(sizes[i] for i in vs))-sum(g(sizes[i]) for i in vs)
             for x,vs in vertices.items()}
    supports=[]
    incident=[[] for i in range(n)]
    counts=[0]*len(edges)
    stats=Counter()
    def recurse(start):
        stats["patterns"]+=1
        zero=[any(u&v for u in incident[i] if not (u>>j&1)
                        for v in incident[j] if not (v>>i&1)) for i,j in edges]
        if any(z and t==2 for z,t in zip(zero,counts)):
            return
        base=4*sum(g(s) for s in sizes)+sum(bonuses[x] for x in supports)
        for h in (hadamard_classes(n) if include_H else (tuple(range(n)),)):
            if any(h[i]==h[j] and (z or t) for z,t,(i,j) in zip(zero,counts,edges)):
                continue
            val=SCALE*base
            chars=[]
            for (i,j),z,t in zip(edges,zero,counts):
                if h[i]==h[j]:
                    kind='H'
                elif t==0:
                    half=any((h[i]==h[a] and b==j) or (h[i]==h[b] and a==j)
                             or (h[j]==h[a] and b==i) or (h[j]==h[b] and a==i)
                             for (a,b),m in zip(edges,counts) if m)
                    kind='O' if (z or half) else 'X'
                elif t==1:
                    kind='R' if z else 'D'
                else:
                    kind='P'
                chars.append(kind)
                val+=sizes[i]*sizes[j]*COST[kind]
            if val>20*SCALE:
                stats[(val-20*SCALE,''.join(chars))]+=1
        for p in range(start,len(choices)):
            x=choices[p]
            if any(len(incident[i])>=4 for i in vertices[x]):
                continue
            if any(counts[i]>=2 for i in indices[x]):
                continue
            if any(sum(bool(y&x) for y in axes)>=3
                   for i,axes in enumerate(incident) if i not in vertices[x]):
                continue
            if any(sum(bool(y&z) for y in incident[i])>=2
                   for i in vertices[x] for z in supports
                   if (x&z) and i not in vertices[z]):
                continue
            for i in vertices[x]:
                incident[i].append(x)
            for i in indices[x]:
                counts[i]+=1
            supports.append(x)
            recurse(p)
            supports.pop()
            for i in vertices[x]:
                incident[i].pop()
            for i in indices[x]:
                counts[i]-=1
    recurse(0)
    return stats

if __name__=='__main__':
    for sizes in [(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5]:
        counts=frames(sizes,True)
        print(sizes,'incidence lists',counts.pop("patterns"),flush=True)
        for (v,t),count in sorted(counts.items()):
            print(t,v,count)
