"""Directed overlap inequalities on edges between unselected sites."""
from kernel import *
S=(0,6,7)
S_COST=2*cap(3*U//2)
S_GAP=min(gmin(3*U//2,M,3*U//2,M,sep(i,j)) for i in S for j in S)
D=[min(gmin(L[i],P[i],3*U//2,M,sep(i,j)) for j in S) for i in range(6)]
TABLE=[
    [],[0,20],[0,25,25],[0,25,25,25],[0,25,25,25,15],[0,25,25,18,0.8,31],
]
def need(i,j):
    return int(10**6*TABLE[max(i,j)][min(i,j)])
def angleS(i,j,n):
    if n==0:return 0
    return D[i]+D[j]+(n-1)*S_GAP
def savings(i,j,x,y,g,n):
    a=max(g,angleS(i,j,n))
    return budget(a)-charge(fu(x)+fu(y)-a)-n*S_COST
def target(i,j,a,b):
    x,X=a;y,Y=b
    g=gmin(x,X,y,Y,sep(i,j))
    for n in range(13):
        threshold=need(i,j)
        if i==4 and j==5 and n>0:threshold=18000000
        if savings(i,j,x,y,g,n)<threshold:return False
    return True
def main():
    assert 12*S_GAP>up(2*arb.pi())
    print('S',S_COST,S_GAP,D)
    for i in range(1,6):
        for j in range(i,6):
            count=check(lambda x,y:target(i,j,x,y),(L[i],P[i]),(L[j],P[j]))
            print(i,j,need(i,j),count,flush=True)
if __name__=='__main__':main()
