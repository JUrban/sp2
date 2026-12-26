"""Interpolate the angular inequalities over short blocks. See radial_blocks.md."""
from radial import *
from blocks import curvature
from decimal import Decimal
from types import SimpleNamespace

q=10**13
def data(n,k,m,v,w,b):
    # All products retain edges exiting the trial supports.
    root,rank=dimensions(n,k,m,v)
    assert root>0 and rank>0
    J,D=action(n,k,m,v)
    val=dot(v,J)
    N=dot(v,v)
    assert val>0
    p=min((q*J.get(i,0))//(x*scale) for i,x in v.items())
    p=min(p,((n+2)*val-2*scale*N)*q//(scale*N*n))
    assert 0<p<q
    jb,db=action(n,k,m,b)
    for i,t in J.items():D[i]-=2*t
    g=norm(D)/(2*scale)
    for i,t in D.items():D[i]=q*(t-2*jb[i])
    for i,x in b.items():D[i]=D.get(i,0)+p*(2*scale)*x
    _,u=action(n,k,m,D,False,True)
    jw,_=action(n,k,m,w,True,False)
    overlap=A(dot(v,w))-A(dot(J,jw))/(scale**2)
    for i,x in w.items():jw[i]=q*jw.get(i,0)-p*scale*x
    rsq=sum(t*t if i in w else (q*t)**2 for i,t in jw.items())
    return SimpleNamespace(
        cost=(root**2/(rank*N)).log(),lam=A(val)/(scale*N),s=A(p)/q,
        g=g,e=norm(D)/(q*2*scale),de=norm(u)/(q*4*scale**2),
        db=norm(db)/(2*scale),overlap=overlap,res=A(rsq).sqrt()/(q*scale))

def prepare(lo,hi,args,a,batch,degree,debug=False,*,vector=None):
    ctx.prec=150
    n,k,m=args[:3]
    assert 2000<=lo<=n<=hi and lo<hi
    if vector is None:
        from propose_radial import propose
        vector=propose(args,a,batch,degree)
    p,v,w,b=vector
    assert type(v) is dict and v and type(w) is dict and w
    assert type(b) is dict and b.keys()==v.keys()
    assert type(a) is int and a>0
    assert all(type(u) is int for u in (n,k,m,lo,hi))
    assert k>=m>=0
    x=data(lo,k,m,v,w,b)
    y=data(hi,k,m,v,w,b)
    N,W,M=norm(v),norm(w),norm(b)
    lower=[0]+[max(min(min(t[i] for t in V) for V in (v,w))-2,z) for i,z in enumerate([k,m,0])]
    upper=[0]+[max(max(t[i] for t in V) for V in (v,w))+2 for i in range(3)]
    upper[2]=min(k,upper[2]);upper[3]=min(m,upper[3])
    R,C=curvature(lo,hi,k,m,lower,upper,True)
    B=A(hi+2*upper[1]+8)
    d=A(hi-lo)
    rad=d*d/8
    eps=A(6)/scale
    eta=C*rad*(R*d).exp()
    assert 0<eta<1
    # Loss from interpolation of J and D. Also bound endpoint differences.
    ej=C*rad+eps
    ed=(B*C+R)*rad+B*eps
    dj=R*d+2*eps
    dd=(B*R+A(1)/2)*d+2*B*eps
    E=(ed+ej)*N+(ej+eta)*M
    diff=(dd+dj)*N+(dj+abs(x.s-y.s))*M
    g=x.g.max(y.g)+(ed+ej)*N
    e=x.e.max(y.e)+E
    de=x.de.max(y.de)+dd*diff/4+B*E+ed*x.e.max(y.e)
    db=x.db.max(y.db)+ed*M
    overlap=x.overlap.min(y.overlap)-((2+ej)*ej+dj*dj/4)*N*W
    res=x.res.max(y.res)+(ej+eta)*W
    assert overlap>0
    rng=A(lo).union(A(hi))
    s=x.s.union(y.s)*(1-eta)
    c=(1-s)/(rng-1)
    t=s+4*c
    assert s>0 and t<1
    Y=(overlap**2/((res/c)**2+(a*W)**2)-4*c*c*g*g)*a/10
    assert Y>0
    L0=(c**3*e*de/(Y*(1-t*t))).sqrt()
    L1=(c**5*M*db/(Y*(1-t*t))).sqrt()
    if debug:print("block",lo,hi,"R,C",float(R*lo),float(C*lo*lo),"D gap",float((x.lam-x.s)*lo/(1-x.lam)),float((y.lam-y.s)*hi/(1-y.lam)),"L",float(L0),float(L1),flush=True)
    data_vector=[x.cost,y.cost,x.lam,y.lam,x.s,y.s,eta,A(max(sum(t) for t in v)+9)/(lo-7)**2]
    return (rng,s,(L0,L1)),data_vector

def results(lo,hi,k,third_row,data_vector,D,T):
    x,y,a,b,s0,s1,eta,M=data_vector
    # Use the same log-coordinate tests as the uniform blocks for both
    # the cost and the Rayleigh lower bound. Keep s linear in n.
    l,h=lo-7,hi-7
    m=M*l*l
    assert k>=2 and 2*m<l
    cap=(l-2*m)/(l+2*m)
    assert m/(l+m)<cap and (2*m+1)/(l+2*m+1)-m/(2*(h+m))<cap
    length=(A(h)/l).log()
    left=A(l).sqrt()*a
    right=A(h).sqrt()*b
    for n in range(lo,hi+1):
        alpha=A(n-lo)/(hi-lo)
        beta=(A(n-7)/(lo-7)).log()/length
        P=((1-beta)*x+beta*y).exp()
        lam=(1-eta)*((1-alpha)*a+alpha*b)
        if third_row:
            chord=((1-beta)*left+beta*right)/A(n-7).sqrt()
            lam=lam.max(chord)
        s=(1-eta)*((1-alpha)*s0+alpha*s1)
        assert 0<s<lam<1
        power=(1-s)/2
        t=A(T*n)/(n-1)
        multiplier=2*(-D*n/(2*(n-1))).exp()/(1-(1+t)*(-t).exp())**2
        yield n,P*(1-s)/(lam-s)*power**(A(n)/2)*multiplier

def decode(pair):
    return A(pair[0]).union(A(pair[1]))

def witness(lo,hi,args,a,batch=10,degree=1,debug=False):
    ctx.prec=150
    params,z=prepare(lo,hi,args,a,batch,degree,debug)
    T=16
    l,h=1,40000
    while h>l+1:
        t=(l+h)//2
        sign,_=pair(*params,A(t)/10000,T)
        if sign<0:l=t
        else:h=t
    D=f'{(l-1)/10000:.4f}'
    assert pair(*params,A(D),T)[0]<0
    out=[]
    for i,x in enumerate(z):
        # Keep the cost and Rayleigh enclosures tolerant of platform variation.
        delta=['1e-6','1e-6','1e-10','1e-10','1e-10','1e-10','1e-12','1e-12'][i]
        mid=Decimal(x.str(23,radius=False))
        out.append([str(mid-Decimal(delta)),str(mid+Decimal(delta))])
    return dict(lo=lo,hi=hi,args=args,a=a,batch=batch,degree=degree,D=D,T=T,proof=out)

def bounds(row,verify=True,*,vector=None):
    ctx.prec=150
    lo,hi,D,T=row['lo'],row['hi'],A(row['D']),row['T']
    z=list(map(decode,row['proof']))
    assert len(z)==8 and type(T) is int
    if verify:
        params,values=prepare(lo,hi,row['args'],row['a'],row['batch'],row['degree'],vector=vector)
        assert pair(*params,D,T)[0]<0
        assert all(box.contains(x) for x,box in zip(values,z))
    for n,b in results(lo,hi,row['args'][1],row['args'][2]>0,z,D,T):
        # Endpoint and exponent boxes are intentionally wider here.
        out=Decimal(b.upper().str(22,radius=False))*Decimal('1.00000000001')
        up=f'{out:.12E}'
        assert 0<b<A(up)
        yield n,up

def stream(path,verify=True):
    prev=None
    for line in Path(path).read_text().splitlines():
        row=json.loads(line)
        for n,b in bounds(row,verify):
            assert prev is None or n==prev+1
            prev=n
            yield n,b

if __name__=="__main__":
    path=Path(__file__).with_name("radial_blocks.jsonl")
    count=0
    for n,value in stream(path):
        count+=1
        if n%2048==0 or n in (3000,3500,5000,6000,10000,12000,14000,15000,16384):
            print(n,value,flush=True)
    print("verified",count)
