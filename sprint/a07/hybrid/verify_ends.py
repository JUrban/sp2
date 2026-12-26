from ends import *
def verify():
 assert budget(S_GAP)>S_COST
 for i in [3,4,5]:
    req=[0,0,0,-9500000,-2400000,-15100000][i]
    count=check(lambda x,s:end(i,x,s)>=req and all(end(i,x,s,n=k)>=5000000 for k in range(1,13)),(L[i],P[i]),(U,P[0]))
    print('F',i,count,flush=True)
 print('F3+',check(lambda x,s:f3strong(x,s)>=0,(L[3],15*U//16),(U,P[0])),flush=True)
 print('F4+',check(lambda x,s:end(4,x,s)>=535000,(U,118*U//100),(U,P[0])),flush=True)
if __name__=='__main__':verify()
