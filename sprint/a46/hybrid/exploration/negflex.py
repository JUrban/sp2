"""Exploratory angular interpolation for binary negative triples."""
from negative import lower,gap,cost,np,acos,sqrt,pi,linprog,lil_matrix
def solve(D,n=5,M=15,ratio=1,detail=False):
    a0=3/sqrt(32)
    classes=[(h,x) for h in [.5,.75,1,1.25,1.5,1.75] if h<4*D*D for x in np.linspace(sqrt(h),2*D,n,endpoint=False)]
    N=len(classes)
    L=[];R=[]
    def add(lst,b):
        L.append(lst)
        R.append(b)
    beta=(D*D-1/pi)*ratio
    for i,(h,x) in enumerate(classes):
        for j,(g,y) in enumerate(classes[:i+1]):
            add([(i,1),(j,1)],gap(x,y,lower(h,g,True)))
    for i,(h,x) in enumerate(classes):
        if h>1:
            add([(i,-beta),(N,-1)],-cost(D,x,0))
        else:
            add([(i,-beta),(N,-1)]+[(N+1+k*N+i,(D*D-a0*a0)/M) for k in range(M)],0)
    for k in range(M):
        d=sqrt(a0*a0+(D*D-a0*a0)*(k+.5)/M)
        for i,(h,x) in enumerate(classes):
            if h>1 or x>=2*d:continue
            for j,(g,y) in enumerate(classes[:i+1]):
                if g>1 or y>=2*d:continue
                c=lower(h,g)
                if c<=1:
                    delta=acos(x/(2*d))+acos(y/(2*d))-gap(x,y,c)
                    if delta>0:add([(N+1+k*N+i,-1),(N+1+k*N+j,-1)],-delta)
    A=lil_matrix((len(L),(M+1)*N+1))
    for row,ls in enumerate(L):
        for j,z in ls:A[row,j]+=z
    costlist=np.zeros(A.shape[1]);costlist[N]=1
    ans=linprog(costlist,A_ub=A.tocsr(),b_ub=R,bounds=[(0,None)]*N+[(None,None)]+[(0,None)]*(N*M),method='highs')
    print(D,n,ratio,ans.fun)
    if detail:
        for i,(h,x) in enumerate(classes):
            print(h,round(x,3),round(ans.x[i],3))
if __name__=='__main__':
    for D in [.578,.58,.585,.59,.595,.6,.61,.62,.625]:
        solve(D,5,12,1)
