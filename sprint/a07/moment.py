"""Dyadic product cells for a strengthened three-layer moment. All arithmetic exact."""
from fractions import Fraction as Q
from itertools import product

def test(k,l,r,a,b,triangle,depth=0):
    assert depth<=12
    possible=set(range(6))
    for u,v,f in product((l,r),(a,b),triangle):
        A=1-u-v
        B=[]
        for w,n,t in zip((0,u,v),k,f):
            B.append(3-10*w+7*w*w-2*(1-w)*A*(n+t)+A*A*(n+t*t))
        total=2*sum(B)-4
        expressions=B+[total+3*x for x in B]
        possible={i for i in possible if expressions[i]<=0}
    if possible:
        return 1,depth
    size,x,y=max((abs(triangle[i][d]-triangle[j][d]),i,j)
                 for i in range(3) for j in range(i) for d in range(3))
    if max(r-l,b-a)*4>=size:
        if r-l>=b-a:
            mid=(l+r)/2
            left=test(k,l,mid,a,b,triangle,depth+1)
            right=test(k,mid,r,a,b,triangle,depth+1)
        else:
            mid=(a+b)/2
            left=test(k,l,r,a,mid,triangle,depth+1)
            right=test(k,l,r,mid,b,triangle,depth+1)
    else:
        t1,t2=triangle.copy(),triangle.copy()
        t1[x]=t2[y]=[(s+t)/2 for s,t in zip(triangle[x],triangle[y])]
        left=test(k,l,r,a,b,t1,depth+1)
        right=test(k,l,r,a,b,t2,depth+1)
    return left[0]+right[0],max(left[1],right[1])

if __name__=="__main__":
    assert __debug__
    count=depth=roots=0
    for k in product(range(8),repeat=3):
        m=7-sum(k)
        if k[1]>k[2] or m not in (0,1,2):
            continue
        verts=[[Q(int(m==1 and i==j or m==2 and i!=j)) for j in range(3)] for i in range(3)]
        for idx in range(3 if m else 1):
            t=verts.copy()
            t[idx]=[Q(m,3)]*3
            c,d=test(k,Q(0),Q(3,7),Q(0),Q(3,7),t)
            count+=c
            depth=max(depth,d)
            roots+=1
    print("Root cells",roots,"terminal cells",count,"maximum depth",depth)
