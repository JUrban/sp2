"""Dimension seven with signed changes to the localized kernel."""
if not __debug__:raise RuntimeError("Assertions required")
from nested_verify import *
def localverify():
    F,eps,base=certificates(prefix="local",lo=71,cap=190)
    file=here/"localized.json"
    blocks=[mq(m)/10**12 for m in json.loads(file.read_bytes())]
    assert len(blocks)==4
    for j,M in enumerate(blocks):
        assert M.nrows()==M.ncols()==7
        positive_definite(M if j==0 else M+Ms[j]*10**6)
    @lru_cache(maxsize=64)
    def anchor(i,j):
        return tensor([blocks],spot(i),spot(j),12)
    @lru_cache(maxsize=8)
    def pair(i):
        V=spot(i)
        return sum(bil(V,M,V)*(1-X**2)**j for j,M in enumerate(blocks))/3
    def mod(den):
        def calc(s,t,P):
            H=base(s,t,P)
            if s==0:
                i,j,k=t
                H+=(anchor(i,j)+anchor(j,k).transpose(2,0,1)+anchor(k,i).transpose(1,2,0))*Q(1,3)
                for j,u in enumerate(t):
                    p=pair(u)
                    assert p.degree()<=12
                    for k,v in enumerate(p.coeffs()):
                        H[tuple(k*int(i==j) for i in range(3))]+=v/den
            return H
        return calc
    return F,eps,mod
def tangent_bound(weights,F,limits,slopes,coeff):
    from radial import charge
    b=[Q(i,10**8) for i in slopes]
    c=[Q(i,10**14) for i in coeff]
    assert len(b)==3 and len(c)==14
    for j in range(4):charge(j,c,sum(weights[j:]+b[j:],Q(0)))
    C=10**6*(theta-dot([u-v for u,v in zip(z,c)],As[0].inv())/2)
    mins=[min((f[n]-s*n,n) for n in r) for f,s,r in zip(F,b,limits)]
    print('intercept',float(C),'separate minima',[(float(v),n) for v,n in mins],flush=True)
    return C+sum(v for v,n in mins)
def run():
    from linear import intercept
    from radial import floors
    from verify import endpoint
    check_data()
    weights=floors()
    uniform=[Q(k,10**5) for k in [108,133,133]]
    C=intercept(250,weights)
    low=min(C-250*n+uniform[0]*comb(n,3) for n in range(132))
    high=min(uniform[1]*comb(n,3)-(uniform[1]-uniform[0])*comb(k,3)
             for n,k in [(186,70),(191,144)])
    F,eps,mod=certificates()
    few=tangent_bound(weights,F,(range(71),range(186),range(132,186)),
        [1268385039,887400000,1260470050],[-3523990653,-22415037,33722601,-199401306,
        -1573026140,-1760617660,-598186913,1751249973,-757576686,539413770,359485772,
        302884064,-261430924,-135892154])
    G,tau,local=localverify()
    many=tangent_bound(weights,G,(range(71,145),range(191),range(132,191)),
        [527630089,803505000,1486175810],[-2859703648,-18038223,-26507623,-26968702,
        -2485142900,-856061839,172119087,846694152,-480317459,-13485221,151198494,
        -13375727,13545685,1279512])
    print('low, high, few, many',*[float(t) for t in (low,high,few,many)],flush=True)
    assert min(low,high,few,many)>1350
    for s in range(3):check(s,uniform[s],modifier=lambda s,t,A:A,extended=(s<2))
    for s in range(3):check(s,eps,modifier=mod,degree=12,extended=True)
    for s,den in [(0,69),(0,142),(1,142),(2,142)]:
        check(s,tau,modifier=local(den),degree=12,extended=True)
    assert endpoint(1350)<Q(316145255100659,10**15)
if __name__=='__main__':run()
