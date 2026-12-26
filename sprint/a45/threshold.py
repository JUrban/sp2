"""Integer clique recurrences and a refined near-pair charge."""
from clique import poly,Q,q,X,nonneg
from pairs import check as verify_pair,A

coefs=[[5078435,21351314,41285600,49999510,36827412,17294161,0,0,0,3091365],
       [7738603,23324527,26227545,14036083],
       [10421121,25325565,21355079,6462827]]

def check():
    fs=[poly(6-j,c) for j,c in enumerate(coefs)]
    ys=[f((2*(j+1)*X-j)/(j+2)) for j,f in enumerate(fs)]
    for j,f in enumerate(fs):
        a,b,c=[q(15),-Q(2,15),-Q(275,1000)][j],Q(1,j+2),[q(51),q(37),q(30)][j]
        nonneg(-f,Q(-1),a)
        nonneg(1-f,a,b)
        nonneg([10,7,5][j]-f.derivative(),a,c)
        nonneg(f.derivative(),a,c)
    assert q(48)**2>Q(2,15)
    assert (q(38)+Q(275,1000)*q(38)/q(80))/Q(647,1000)<1
    c0,c1,c2=[Q(c[0],10**7) for c in coefs]
    h0,h1,h2=[f(1) for f in fs]
    b1,b2=45*c1-h1,21*c2-h2
    B=b1*b2-c2*110
    a,b,v=Q(1672,240000),Q(23,6000),Q(1673,10000)
    assert min(B,b1,b2)>0
    for n in (77,78,79):
        K=B*n*(n*c0-h0)-b2*n*c1*506
        L=b1*n*(n*c0-h0)-n*c1*506
        assert a*K+b*L>{77:455,78:552,79:651}[n]
        print('integer clique',n,float(a*K+b*L))
    d0,d1,d2=2*(a*B+b*b1),28*(a*b2+b),364*a
    assert 7*(10*d0+10*d1+13*d2)+36*v*850<6000
    assert 756*(a*b2+b)+25*d2+36*v*91<700
    W=sum(d*(f-f(q(15))) for f,d in zip(ys,[d0,d1,d2]))
    assert W(q(48))<10
    near=(Q(2),A)
    for l,r,x in [(-100,-91,50),(-91,-87,4),(-87,15,0),(15,22,0),(22,25,5),(25,30,18),(30,48,45),
                  (48,49,45),(49,50,0),(50,51,0)]:
        offset=0*X
        if 15<=l<48:offset=W/10**6
        if l==48:offset=(Q(1,2)-X)*Q(7,10000)
        if l==49:offset=(Q(1,2)-X)*Q(47,10000)
        if l==50:offset=(X-Q(1,2))/1000
        verify_pair((near,near,(q(l),q(r))),0,None,None,x+Q(9,1000),offset=offset,law=(l==50))

if __name__=='__main__':check()
