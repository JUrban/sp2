"""Verifies the linear count inequalities against Li's data."""
from common import *
def D(j):
    pi2=Q(9869604401089358618834490999877,10**30)
    assert arb(pi2)>arb.pi()**2
    d=X
    cap=pi2*(4*R**5/15-R**4*d/4+R**2*d**3/24-d**5/320)
    v=ph[j]
    return (cap+sum(bil(v,m,v) for m in As)/2+
            sum(M[i,13]*v[i] for i in range(13))+
            sum(sum(shell[0].entries()) for shell in Bs[j:])*Q(1,6))
Ds=[D(j) for j in range(4)]
dom=[(2,0,A),(A,0,breaks[1]),(breaks[1],1,breaks[2]),
     (breaks[2],2,B),(B,2,breaks[3]),(breaks[3],3,Q(13,5))]
def intervals(lo,hi,n):
    for i in range(n):
        yield (lo+(hi-lo)*Q(i,n),lo+(hi-lo)*Q(i+1,n))
def quad(v,W):
    return (v.transpose()*W*v)[0,0]
def col(v):
    return Mat([v]).transpose()
J=As[0].inv()
z=col([M[i,13] for i in range(13)])
inv=[m.inv() for m in As[:7]]
def cosine(d,e,t=Q(2)):
    return (d*d+e*e-t*t)/(2*d*e)

def check():
    rows=json.loads((here/'tangentb.json').read_text())
    assert len(rows)==6
    frame=json.loads((here/'frame.json').read_text())
    v0=col([f(2) for f in ph[0]])
    a2=quad(v0,As[2])
    w=(As[2]*v0*(1/a2)).entries()
    assert a2>Q(1,20)
    mark=[dom[1],(dom[2][0],1,Q(11,5)),(Q(11,5),1,dom[2][2]),dom[3]]
    for k,row in enumerate(rows+[frame]):
        marked=k<4
        deg=6 if marked else 0
        assert len(row)==13*(deg+1)+1
        data=[Q(v,10**14) for v in row]
        r=data[-1]
        cc=[data[13*l:13*(l+1)] for l in range(deg+1)]
        intercept=M[13,13]/2-quad(z-col(cc[0]),J)/2
        for l in range(1,deg+1):
            intercept-=quad(col(cc[l]),inv[l])/2
        if not marked:
            n=[44,46,45][k-4]
            if n==44: assert r<0
            if n==46: assert r>0
            intercept+=n*r
        else:intercept+=r
        for i,(lo,j,hi) in enumerate(dom):
            if not marked and i in (1,2,3):continue
            v=ph[j]
            polys=[sum(q*f for q,f in zip(c,v)) for c in cc]
            polys[0]-=Ds[j]
            if not marked and i==0:polys[0]-=r
            if k==6:
                weight=sum(q*f for q,f in zip(w,v))
                assert min(bernpolys([weight],lo,hi,3).entries())>=(1 if i==0 else 0)
                polys[0]-=weight/1000
            if marked:
                u=cosine(mark[k][2],hi)
                args=[(-1,u,Q(0))]
                if i<4:args=[(-1,Q(3,10),Q(0)),(Q(3,10),u,Q(70,10**6))]
            else: args=[(0,0,Q(0))]
            for d,e in intervals(lo,hi,4 if marked else 6):
                V=bernpolys(polys,d,e,6)
                for a,b,y0 in args:
                    for x,y in intervals(a,b,5 if marked else 1):
                        Z=bernpolys(G[:deg+1],x,y,deg)
                        assert min((V*Z.transpose()).entries())+y0>=0
            if marked and j==mark[k][1] and i in (1,2,3):
                for a,b in intervals(mark[k][0],mark[k][2],4):
                    assert min(bernpolys([sum(polys)-r],a,b,6).entries())>=0
        print('count',k,float(intercept))
        assert intercept>(Q(-46,1000) if k==6 else Q(870,10**6))
if __name__=='__main__':check()
