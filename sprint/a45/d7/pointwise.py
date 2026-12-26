from volume import *
from radial import positive
def numden(h,d):
    c=6+2*d
    p=6*(ratio-d)-d*d-(3+2*ratio)*h
    q=6-2*h
    L=half+h
    num=sum(coeffs[j]*(p/c**2)**j*L**(6-j)*sum(comb(j,k)*mom[k]*q**k*(L-q/3)**(j-k) for k in range(j+1)) for j in range(7))
    return Q(98696045,10**7)*10**6/120*p**5*num, c**3*q**2*L**6
K=Poly([Q(a,10**9) for a in [2593921913,-56364085116,480282282044,-1957326737443,
                             3463694140934,-399897995989,-4953506978830,2778485496793,-2435716152027]])
K1=Poly([Q(a,10**9) for a in [2334092928,-51840332870,451739987236,-1885041972684,
                              3431482237426,-493764553761,-4970193369922,2900236632446,-2608631390679]])
K2=Poly([Q(a,10**9) for a in [29856466,-1617762065,34823582384,-369499050797,
                              1886516671462,-3189586925291,-3708230696127,1734235832425,-3830307340562]])
def majorant(d,K,cut):
    h=cut*X
    a,b=numden(h,d)
    positive(K(h))
    positive((half+h/2)*(K(h)*b)**2-a**2)
def polynomial(d,K):
    import numpy as np
    # h=3/2-x-y-z, 1+r=1.5+h/2-det
    m=K(3*half-X)
    terms={(0,0,0):Q(5,4),(1,1,1):Q(-2)}
    for j in range(3):
        terms[tuple(int(i==j) for i in range(3))]=-half
        terms[tuple(2*int(i==j) for i in range(3))]=Q(1)
    A=np.full((d+1,)*3,Q(0),object)
    for i,j,k in product(range(9),repeat=3):
        n=i+j+k
        if n>8:continue
        v=m[n]*comb(n,i)*comb(n-i,j)
        for (u,w,y),a in terms.items():A[i+u,j+w,k+y]+=v*a
    return A
def test(U,eps,s=0):
    from triples import bern_exact,ceil,split
    d=breaks[s]/2-1
    cut=(6*(ratio-d)-d*d)/(3+2*ratio)
    assert 0<cut<2*ratio
    H=(K,K1,K2)[s]
    majorant(d,H,cut)
    R=U+polynomial(len(U)-1,H)
    b=((half-cut,half),)*3
    scale=10**8
    target=int((-eps*scale).floor())
    F=ceil(bern_exact(R,b),scale)
    assert abs(F).max()<2**48
    count=0
    def rec(T,box,k):
        nonlocal count
        count+=1
        if T.max()<=target:return
        if box[0][0]>box[1][1] or box[1][0]>box[2][1]:return
        if sum(half-c for a,c in box)>=cut:return
        if T.min()>target or k==0:
            raise RuntimeError([float(x) for x,y in box],[float(y) for x,y in box],float(T.min())/scale,float(T.max())/scale,k)
        i=max(range(3),key=lambda j:box[j][1]-box[j][0]);a,c=box[i];m=(a+c)/2
        for ab,H in zip([(a,m),(m,c)],split(T,i)):
            rec(H,box[:i]+(ab,)+box[i+1:],k-1)
    rec(F,b,66)
    print('pointwise',count)
if __name__=='__main__':
    from triples import poly
    test(poly(0,(6,6,6)),Q(1,1000))
