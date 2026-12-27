"""Rational verification of the graph and frame comparisons in bridge.tex."""
from fractions import Fraction as Q
from angle_check import (need,add,lin,sq,positive,evaluate,harm,a,b,D,G,zonals,
    upper_root,Y)

m0=2150
Z=6
error=14300
excess=1200
bad=279
LIM=Q(4,3)

def check():
    need(D==[0,Q(1,1024),Q(-5,4096),Q(1,4096)])
    need(min(a)>0)
    need(harm(b)==[0,Q(-1,256),Q(1,256),0])
    # Off-diagonal errors below one. Check against e/500 and e/80.
    C=[0,Q(1,36),Q(-1,18),Q(1,36)]
    for l,r,e in [(0,Q(1,2),[0,1]),(Q(1,2),1,[1,-1])]:
        positive(add((Q(1,500),e),(-1,sq(D))),l,r)
        positive(add((Q(1,80),e),(-1,sq(C))),l,r)
    O=[Q(h,48) for h in (0,-8,9,-1)]
    positive(add((Q(1,6),O),(-1,C)),1,LIM**2)
    need(2200*40*500>error*3072)
    # Classes occupied by sums of contacts.
    need([evaluate(G,q*q) for q in (0,1,2,4)]==[Q(1,240),Q(1,72),0,Q(983,720)])
    positive(add((1,lin(Q(1,30))),(-1,G)),0,LIM**2)
    need(1+m0+Q(383,43200)*m0**2-m0*Q(983,720)>32768)
    need(1+2*m0*Q(383,43200)-Q(983,720)>0)
    print('Class, error and line comparisons pass')

    # Common-neighbor correction for the enlarged range of link angles.
    H=zonals(15,1)
    J=add((Q(243,1190),lin(1)),(-Q(189,10),H[3]),(-Q(1296,85),H[4]))
    need([evaluate(J,v) for v in [-1,Q(-1,3),0,Q(1,3),1]]==[Q(27,7),0,0,1,-Q(1188,35)])
    positive(add((1,J),(1,lin(1))),-Q(1,9),Q(1,9))
    need(1-Q(243,1190)>Q(159,200) and Q(1188,35)<34 and 2*14<56)

    # Two degree tests expressed in t^2, t the absolute inner product.
    B1=[Q(144,5)*(v-Q(7,144)*c) for v,c in zip(b,[Q(1,16),Q(15,16),0,0])]
    B2=[Q(64,3)*(v-4*w) for v,w in zip(b,a)]
    need(harm(B1)==[0,Q(-1,5),Q(9,80),0])
    need(harm(B2)==O)
    def bound(B):
        L=harm(B)
        need(evaluate(L,4)==1 and B[0]>0)
        R=harm([0]+[v*v/w for v,w in zip(B[1:],a[1:])])
        r=evaluate(R,4)
        s=evaluate(R,16)
        positive(add((1,[r]),(-1,R)),0,LIM**2)
        need(s>r>0)
        return m0*B[0]-evaluate(L,16),r,s
    c,r,s=bound(B1)
    print('First degree polynomial',c,r,s)
    for m,d in [(1,54),(2,90),(14,139)]:
        need(c>d and (c-d)**2>Z*(r+(s-r)/m))
    need(4*14<=56+4)
    # A row with a rounded defect costs at least 17/50 of a pair mean.
    h=Q(17,50)*(bad+1)
    need((1-2*Q(4,25))/2==Q(17,50))
    need(h*c-h**2*(r+s)/(8*1000)>error)
    print('Any',bad+1,'defects cost at least',int(h*c-h**2*(r+s)/8000))
    c,r,s=bound(B2)
    print('Second degree polynomial',c,r,s)
    table=[(14,150,69),(70,237,209),(210,253,254),(255,255,bad)]
    need(13<56//2)
    for m,d,hi in table:
        lo=c-Q(excess,m)
        need(lo>d and (lo-d)**2>Z*(r+(s-r)/m))
        v=Q(d,2)
        need(Q(159,200)*v*v+21*v>56*(hi-1))
    print('Triangle closure passes')

    # Additive functions and frames.
    coeff=[Q(1,800),Q(357,8800),Q(119,400),Q(2907,4400)]
    need(harm(coeff)==[sum(Y[3][j]*Y[3][2*k-j] for j in range(4) if 0<=2*k-j<4) for k in range(4)])
    need(add((Q(80,9),Y[3]),(Q(10,9),Y[1]))==[0,Q(-1,6),0,Q(1,6)])
    need(max(u/v for u,v in zip(coeff[1:],a[1:]))<=Q(224,125))
    need(Q(error,80)+Q(excess,6)<380)
    op=Q(80,9)*(Q(2200,800)+upper_root(Z*Q(224,125)))-10+upper_root(Q(380))
    need(2*op<128<139)
    print('Twice spectral upper bound below 128, lower bound 139')
    need(harm([Q(1,96),Q(9,32),Q(17,24),0])==[0,0,Q(1,256),0])
    def frame(c):
        return m0*(Q(1,16)-c/96)-upper_root(Z*((Q(15,16)-c*Q(9,32))**2/a[1]+(c*Q(17,24))**2/a[2]))
    need(frame(Q(0))>118 and frame(Q(9,5))-bad*Q(5,36)>45)
    need(Q(error,2)<4*118*45)
    need(Q(m0,144)-upper_root(Z*(Q(15,16*25)/a[1]+Q(17,24)/a[2]))>Z*Q(15,16)/(a[1]*m0))
    print('Frame bounds 118, 45 and perfection pass')

if __name__=="__main__":check()
