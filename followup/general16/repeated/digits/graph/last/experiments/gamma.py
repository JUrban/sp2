from first import *
def thres(target,mode=0):
 A={}
 @lru_cache(None)
 def need(b,g,q):
    maxmass=256/b+2/g
    if q==1 or maxmass<target:return min(target,maxmass)
    m=1e5
    for r in range(2,q+1):
        x=need(b,g,r-1)
        if x>=maxmass:break
        ys=[need(b*j,g*(j if j%2 else j//2),q) for j in range(r,(q+1) if q<13 else 15)]
        y=max(ys)
        lo=x
        hi=1e3
        for _ in range(28):
            s=(lo+hi)/2
            t=norm(q)/g*((3+s/(s-x))/4 if x/s<.8 else sqrt(x/(s-x)))
            if s>2*t+y:hi=s
            else:lo=s
        if hi<m:A[b,g,q]=(r,hi,x,y,(hi-y)/2);m=hi
    return min(m,maxmass)
 print(target,need(1,1,13))
 return A
if __name__=="__main__":
 for t in (7,8,9,10,11,12,13,14,15):
    A=thres(t)
 for k in sorted(A):
    if k[0]==1 or (k[0]<=14 and k[2]==13):print(k,A[k][0],*(round(x,3) for x in A[k][1:]))

def start(t,A):
 V={1:t}
 for q in range(2,14):
    m=A[1,1,q][1]+norm(q)
    rbest=-1
    for r in range(2,q+1):
       x=V[r-1]
       y=max(min(A.get((j,j if j%2 else j//2,q),(None,1e3))[1],256/j+2/(j if j%2 else j//2)) for j in range(r,(q+1) if q<13 else 15))+norm(q)
       lo=x;hi=100
       for _ in range(30):
          s=(lo+hi)/2
          d=norm(q)*((3+s/(s-x))/4 if x/s<.8 else sqrt(x/(s-x)))
          if s>2*d+y:hi=s
          else:lo=s
       if hi<m:m=hi;rbest=r
    V[q]=m
    if q==13: print(rbest,*(round(V[j],2) for j in (2,3,4,5,8,13)))
 return V
