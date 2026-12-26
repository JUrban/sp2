"""Independent D5 availability bounds by weighted incidence inequalities."""
from itertools import combinations, product
from functools import cache

R=[x for x in product(range(-1,2),repeat=5) if sum(y*y for y in x)==2]
U=set(range(40))
N=[{j for j,y in enumerate(R) if sum(a*b for a,b in zip(x,y))>=1} for x in R]
J=N[0]-{0}
assert 0 in N[0] and len(J)==12

@cache
def weights(m):
    return [(1,)*m]+[a for a in product(range(2),repeat=m) if 1 in a]

def rule(G,S,E,L):
    demand=[len(N[s]-E)-2 for s in S]
    for w in weights(len(S)):
        load=[sum(wi for wi,s in zip(w,S) if s in N[v]) for v in U-E-G]
        if sum(sorted(load,reverse=True)[:L])<sum(i*j for i,j in zip(demand,w)):
            return max(w)
    raise AssertionError((G,S,E,L,demand))

def verify(h,g):
    q=(10-g if h==0 else 9 if h==1 and g else 10)
    cases=[0]*2
    for Z in combinations(U-{0},h):
        H=set().union(*(N[i] for i in Z))
        if h==3 and len(H)!=21: continue
        Z=set(Z)
        for G in combinations(J-H,g):
            G=set(G)
            E=(N[0]-G)|H
            L=19+h-len(E)
            if L<0: continue
            t=max(0,13-len(J&Z)-q)
            for S in combinations(J-G-Z,t):
                k=rule(G,S,E,L)
                cases[k]+=1
    print("Omissions",h,"good neighbors",g,"bound",q,"cases by max weight",cases,flush=True)

if __name__=="__main__":
    assert __debug__
    for h in range(4):
        for g in range(3):
            verify(h,g)
