"""Numerical search for angular multipliers. Only verify.py certifies an endpoint."""
from decimal import Decimal
from math import floor
from time import perf_counter
import csv
import warnings
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
from scipy.optimize import linprog,brentq,OptimizeWarning
from angles import HERE,a03,arb,ctx,angle,mult
from verify import arb_poly,positive,multiply,verify

warnings.filterwarnings('ignore', category=OptimizeWarning, message='Unrecognized options detected.*')


def estimate(n,k,u):
    j=np.arange(k,dtype=float)
    d=2*j+n-2
    a=-(n-2)/(d*(d+2))
    a[-1]-=u*k/(n+2*k-2)
    h=j*(j+n-2)/(d*d)
    return eigvalsh_tridiagonal(a,np.sqrt(h[1:]),check_finite=False,
                                 select='i',select_range=(k-1,k-1))[-1]


def columns(n,F,m):
    """Compute angular basis by recurrence, then keep selected rows for LP."""
    count=len(F)+2*m+1
    keep=np.r_[0:3,3:len(F)-n//30:20,len(F)-n//30:count]
    out=[]
    X=F
    zeros=[arb(0)]*2
    for j in range(m+1):
        Y=mult(n,X)
        out.extend((X,Y))
        if j<m:
            Z=mult(n,Y)
            X=[x-z for x,z in zip(X+zeros,Z)]
    rows=[]
    for i in keep:
        terms=[x[i] if i<len(x) else arb(0) for x in out]
        scale=F[0] if i==0 else max(abs(x) for x in terms)
        rows.append([float(x/scale) for x in terms])
    return np.array(rows)


def fit(s,n,T,m,cols,cap=3000,small=1e-8,slack=.008):
    """G=sum(a_j+b_j*t)(1−t²)^j, minimize G(1) subject to fixed constant coefficient."""
    js=np.arange(m+1)[None,:]
    ts=np.linspace(-1,float(s),220)[:,None]
    G=np.stack(((1-ts**2)**js,ts*(1-ts**2)**js),axis=2).reshape(len(ts),-1)
    c=(1-float(s))/(n-1)
    ts=np.linspace(float(s)-T*c*1.25,float(s)+4*c,12)[:,None]
    L=(1-ts**2)**js
    LD=-2*ts*js*(1-ts**2)**(js-1)
    derivative=np.stack((LD,L+ts*LD),axis=2).reshape(len(ts),-1)
    costs=np.r_[1.,1.,np.zeros(2*m)]
    A=np.vstack([cols[1:],G,-derivative])
    scales=np.max(abs(A),axis=1)
    C=A/scales[:,None]
    b=np.full(len(C),small)
    b[-len(G)-len(derivative):-len(derivative)]=(1e-6+slack*(1+np.linspace(-1,float(s),len(G)))**2)/scales[-len(G)-len(derivative):-len(derivative)]
    b[-len(derivative):]=slack/scales[-len(derivative):]
    C*=1e4
    b*=1e4
    res=linprog(costs,A_ub=-C,b_ub=-b,A_eq=cols[:1,:],b_eq=np.array([1.]),
                bounds=(-cap,cap),method="highs",
                options={"primal_feasibility_tolerance":1e-9,
                         "dual_feasibility_tolerance":1e-9,"threads":1,"small_matrix_value":1e-12})
    if not res.success or res.fun<=0 or res.fun>=1:
        return None
    h=arb_poly([1,0,-1])
    v=arb_poly([])
    for j in range(m,-1,-1):
        v=v*h+arb_poly([arb(f'{x:.16e}') for x in res.x[2*j:2*j+2]])
    return ' '.join(x.str(32,radius=False) for x in v.coeffs())


def cutoff(n):
    return min(30,max(13,round(13+5*np.log(n/97))))


def make(n,k,us,T):
    row=dict(dimension=str(n),degree=str(k),parity='0',u=us,
             left=f'{estimate(n,k,float(us)):.17f}',T=str(T))
    n,k,u,s,sq,F=angle(row)
    ctx.prec=200
    a03.T=T
    f=lambda D: float(a03.envelope(n,k,0,u,s,arb(D)))
    x=brentq(f,3.,3.999999,xtol=1e-11)
    row['D']=f'{floor(x*1e8)/1e8-1e-8:.8f}'
    D=arb(row['D'])
    assert a03.envelope(n,k,0,u,s,D)<0
    return row,n,k,s,F,a03.density(n,k,0,u,s,D)


def finish(data,g):
    row,n,k,s,F,bound=data
    row=row.copy()
    row['multiplier']=g
    G=arb_poly([arb(c) for c in g.split()])
    if G.degree()>0:
        T=int(row['T'])
        c=(1-s)/(n-1)
        C=1/(2*(n-1)*(1-arb(T)/(3*(n-1))))
        if not positive(G,arb(-1),s):
            eps=arb('1e-10')
            while eps<G(1)/12 and not positive(G+eps,arb(-1),s):
                eps*=4
            if eps>=G(1)/12: raise ValueError('G negative')
            G=G+eps
            row['multiplier']=' '.join(x.str(35,radius=False) for x in G.coeffs())
            G=arb_poly([arb(c) for c in row['multiplier'].split()])
            if not positive(G,arb(-1),s): raise ValueError('G negative')
        if not positive(-G.derivative(),s-c*T*(1+C*T),s+c*arb(row['D'])):
            raise ValueError('derivative')
        H=multiply(n,F,G.coeffs())
        if not all(x>0 for x in H): raise ValueError('PD failure')
        bound*=G(1)*F[0]/H[0]
    z=Decimal(bound.str(25,radius=False))
    step=Decimal(10)**(z.adjusted()-11)
    upper=z.quantize(step)+step
    while not bound < arb(str(upper)):
        upper+=step
    row['upper']=str(upper)
    return row


def candidate(n,k,m,us='1',verbose=False):
    data=make(n,k,us,cutoff(n))
    s,F=data[3:5]
    cols=columns(n,F,m)
    for cap,small,slack in [(3e6,2e-7,.012),(3e5,1e-7,.03),(3e4,1e-7,.06),(3e3,1e-7,.1)]:
        g=fit(s,n,cutoff(n),m,cols,cap,small,slack)
        if g is not None:
            try: return finish(data,g)
            except ValueError as e:
                if verbose: print(n,m,cap,e)
    return None

def find(old):
    n=int(old['dimension'])
    choices=[]
    if n<300:
        data=make(n,int(old['degree']),old['u'],cutoff(n))
        choices.append(finish(data,'1'))
    if n>=145:
        ks=[round(.08*n)]
        if n<300:
            ks+= [round(.08*n)-1,round(.08*n)+1,round(.08*n)+2]
        for k in ks:
            for u in (['1','.5'] if n<300 else ['1']):
                if (1-estimate(n,k,float(u)))*np.exp(-4/(n-1))<=.5:
                    continue
                m=max(2,min(36,round(n*.009)+1))
                row=candidate(n,k,m,u)
                if row:
                    choices.append(row)
        if not choices:
            print(n,'retrying',flush=True)
            for m in [20,12,8,4,2]:
                row=candidate(n,round(.078*n),m)
                if row:
                    choices.append(row)
                    break
    if not choices:
        for m in [4,2]:
            row=candidate(n,int(old['degree']),m)
            if row:
                choices.append(row)
                break
    ans=min(choices,key=lambda r: Decimal(r['upper']))
    assert Decimal(ans['upper'])<Decimal(old['upper']), n
    return ans


if __name__=='__main__':
    with (HERE.parent/'a03'/'certificates.csv').open() as f:
        rows=list(csv.DictReader(f))
    start=perf_counter()
    with (HERE/'certificates.csv').open('w') as f:
        for i,old in enumerate(rows):
            row=find(old)
            if not i:
                writer=csv.DictWriter(f,row.keys(),lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
            if (i+1)%100==0 or i<5:
                f.flush()
                print(i+1, row['dimension'],row['upper'],
                      'ratio %.8f'%(Decimal(row['upper'])/Decimal(old['upper'])),
                      'time %.1f'%(perf_counter()-start),flush=True)
