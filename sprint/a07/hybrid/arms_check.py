from ends import *
T4=118*U//100
T5=127*U//100
TH=11*U//10
def arm(a,b,s):
 x,X=a;y,Y=b
 g=gmin(x,X,y,Y,U//4)
 e=savings(5,4,x,y,g,0)
 pe=budget(g)-cap(x)-charge(fu(y)-fl(X)-g)
 return max(end(5,a,s)+e,end(5,a,s,promote=True)+pe)
def ordinary(a,b,s):return arm(a,b,s)>=550000
def both(a,b,s,t):return arm(a,b,s)+end(4,b,t)>=0
def other(a,b,s):
 x,X=a;y,Y=b
 g=gmin(x,X,y,Y,U//4)
 e=savings(5,4,x,y,g,0)
 f=end(4,b,s)
 return f+e>=1100000
def high(i,j,c,a,b,goal):
 x,X=a;y,Y=b
 g=gmin(x,X,y,Y,c)
 return all(savings(i,j,x,y,g,n)>=goal for n in range(13))
def verify():
 sx=(L[0],P[0])
 xx=(L[5],P[5])
 yy=(L[4],P[4])
 print('354',check(lambda x,y:high(3,5,U//2,x,y,25000000),(15*U//16,P[3]),xx),flush=True)
 print('54c',check(lambda x,y:high(5,4,3*U//4,x,y,18000000),xx,yy),flush=True)
 print('4+45',check(other,xx,yy,sx),flush=True)
 print('5+54H',check(lambda x,s:end(5,x,s)>=2000000,(L[5],T5),(TH,P[0])),flush=True)
 print('5+54a',check(lambda x,s:end(5,x,s,minangle=1260000000)>=-200000,(L[5],T5),(U,TH)),flush=True)
 for a,b in [((T5,P[5]),yy),((L[5],T5),(T4,P[4]))]:
    print('5+54',check(ordinary,a,b,sx),flush=True)
    print('5+54+4',check(both,a,b,sx,sx),flush=True)
if __name__=='__main__':verify()
