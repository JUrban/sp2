"""Independent, rational and integer-only checks of average BV3 caps."""
import json
from math import comb, factorial, prod
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat as Matrix, fmpq_mpoly_ctx, fmpq_poly as Polynomial
from flint import fmpz_mat
from tempfile import TemporaryDirectory
import subprocess
from functools import cache


HERE = Path(__file__).resolve().parent
SPRINT = HERE.parents[1]
RESEARCH = SPRINT.parent/'external/alexlegeartis_SpherePackings/research'
CERTS = SPRINT/'a09'/'strong'/'certificates'
DIRECTORIES = (CERTS, SPRINT/'a19/bv3/certificates', SPRINT/'a06/bv3/certificates')


def path_for(n):
    paths = [base/f'd{n}.json' for base in DIRECTORIES]
    return next(p for p in paths if p.exists())


def dimensions(args):
    return list(map(int,args)) or sorted({int(p.stem[1:]) for base in DIRECTORIES for p in base.glob('d*.json')})

ctx = fmpq_mpoly_ctx.get(('u','v','t'))
u,v,t = ctx.gens()
one = ctx.constant(1)
X = Polynomial([0,1])


def hexexact(s):
    """Read hex significand times a power of two, without binary64 arithmetic."""
    significand, exponent = s.split('p')
    a,_,b = significand.partition('.')
    return Q(int(a+b,16))*Q(2)**(int(exponent)-4*len(b))


def entry(pair):
    assert len(pair) == 2
    return sum(map(hexexact,pair))


def gegen(n,j,x,rad2=1):
    """Homogenized C_j for parameter (n-2)/2. rad2 is the square of the radius."""
    return sum(Q((-1)**h*prod(range(n-2,n-2+2*(j-h),2)),
                 2**h*factorial(h)*factorial(j-2*h))*x**(j-2*h)*rad2**h
               for h in range(j//2+1))


def positive_definite(rows):
    assert all(len(r) == len(rows) for r in rows)
    assert all(rows[i][j] == rows[j][i] for i in range(len(rows)) for j in range(i))
    assert all(Matrix([r[:m] for r in rows[:m]]).det()>0 for m in range(1,len(rows)+1))


def build(w):
    n,d = w['dim'],w['d_bv']
    assert type(n) is int and n>=4 and type(d) is int and d>=2
    c = hexexact(w['s0_hex'])
    a = [entry(z) for z in w['a']]
    assert 0<len(a)<=2*d and min(a)>=0
    b,e,f = [entry(w['b'][k]) for k in ('b00','b01','b11')]
    positive_definite([[b,e],[e,f]])
    assert len(w['G'])==d+1
    W = 0*one
    for k,g in enumerate(w['G']):
        m = d+1-k
        assert g['k']==k and g['order']==m and len(g['entries'])==m
        rows = [list(map(entry,r)) for r in g['entries']]
        positive_definite(rows)
        A = [gegen(n+2*k,j,u) for j in range(m)]
        B = [gegen(n+2*k,j,v) for j in range(m)]
        factor = gegen(n-1,k,t-u*v,(1-u**2)*(1-v**2))/comb(n+k-4,k)
        W += factor*sum(A[i]*B[j]*rows[i][j] for i in range(m) for j in range(m))
    tri = (W+W.compose(u,t,v)+W.compose(v,t,u))/3+f
    assert tri == tri.compose(v,u,t) == tri.compose(t,v,u)
    obj = 1+b+sum(a)+W(1,1,1)
    # Three choices of the repeated entry, evaluated on the trivariate polynomial.
    diagonal = W.compose(u,u,one)
    diag = sum(X**j*coef for (j,h,l),coef in diagonal.to_dict().items() if h==l==0)
    assert diagonal.degrees()[1:]==(0,0)
    collapsed = diagonal+W.compose(one,u,u)+W.compose(u,one,u)
    pair = sum(X**j*coef for (j,h,l),coef in collapsed.to_dict().items() if h==l==0)
    assert collapsed.degrees()[1:]==(0,0)
    pair += 1+2*e+f+sum(ak*gegen(n,j,X)/comb(n+j-3,j) for j,ak in enumerate(a,1))
    cross = 2*sum(X**j*coef for (j,h,l),coef in W.compose(one,u,u).to_dict().items() if h==l==0)
    assert cross(1)==2*diag(1)==2*W(1,1,1)
    return c, obj, pair, tri, diag, cross


def strictly_positive(p,low,high):
    assert low < high and p(low)>0 and p(high)>0
    chain = [p,p.derivative()]
    while chain[-1]:
        rem = -(chain[-2]%chain[-1])
        chain.append(rem/abs(rem.leading_coefficient()) if rem else rem)
    def changes(x):
        signs = [s>0 for h in chain if (s:=h(x))]
        return sum(a!=b for a,b in zip(signs,signs[1:]))
    assert changes(low) == changes(high)


def corner(pair,x,y):
    # pair(x)+2*pair(sqrt(y)) = a+b*sqrt(y).
    a = pair(x)+2*sum(pair[j]*y**(j//2) for j in range(0,len(pair),2))
    b = 2*sum(pair[j]*y**(j//2) for j in range(1,len(pair),2))
    assert y>0
    if b>=0:
        assert a<0 and a*a>b*b*y
    else:
        assert a<0 or a*a<b*b*y


def weighted_triangle(pair,k,T,extra=None):
    """Check all closed triangles via a polynomial on a compact rectangle."""
    from flint import fmpz_mpoly_ctx
    from math import isqrt
    x,y=fmpz_mpoly_ctx.get(('x','y')).gens()
    U,V=1+x*y,1+x
    h=pair.degree() if extra is None else max(pair.degree(),extra.degree())
    assert pair.denom()>0
    # Homogeneous Horner: b^h * numerator(a/b).
    def value(poly,a,b):
        coef=poly.numer()
        s,p=coef[h]+0*x,1
        for j in range(h-1,-1,-1):
            p*=b
            s=a*s+p*coef[j]
        return s
    def opposite(a,b,d):
        A,B=a*a+b*b-d*d,2*a*b
        main=value(pair,A,B)
        if extra is not None:
            assert extra.denom()>0
            diag=value(extra,A,B)*pair.denom()
            main=2*(U*V)**(2*k)*(main*extra.denom()-diag)
            main+=d**(2*k)*(a**(2*k)+b**(2*k))*diag
        return d**(2*k+h)*main
    f=opposite(U,V,1)+opposite(1,V,U)+opposite(1,U,V)
    D,m=4*h+2*k,3*h+2*k
    if extra is not None:
        D+=4*k
        m+=2*k
    z=fmpz_mat(D+1,m+1)
    for (i,j),a in f.to_dict().items():
        assert i<=D and j<=m
        z[i,j]=a
    den=2**32 if extra is None else 2**18
    num=isqrt(int((T*den*den).floor()))+1-den
    assert num>0 and (num+den)**2>T*den**2
    # Bernstein coefficients on [0,num/den] x [0,1], scaled by positive constants.
    def transform(d,b=1,e=1):
        col=[factorial(j)*factorial(d-j)*b**j*e**(d-j) for j in range(d+1)]
        return fmpz_mat([[comb(i,j)*col[j] for j in range(d+1)] for i in range(d+1)])
    B=transform(D,num,den)*z*transform(m).transpose()
    assert max(B.entries())<0


def cyclic(c,pair,power=0,extra=None,joint=None):
    T = 1/(2*(1-c))
    assert 1<T<2 and (power or T<=Q(11,10))
    if joint is None:
        strictly_positive(-pair,Q(-1),Q(1,2))
    else:
        z,adj=joint
        strictly_positive(-pair-adj,Q(-1),z)
        strictly_positive(-pair,z,Q(1,2))
    assert type(power) is int and power>=0
    if 0<power<=36 or extra is not None:
        assert power>0
        weighted_triangle(pair,power,T,extra)
        return T
    if power:
        H,rem=divmod(pair-pair(Q(1,2)),X-Q(1,2))
        assert not rem
        for q in (H,H.derivative(),4*power*H-(4*T-1)*H.derivative()):
            strictly_positive(q,1-T/2,c)
        return T
    dp = pair.derivative()
    strictly_positive(dp.derivative(),1-T/2,c)
    strictly_positive(dp.derivative()-4*dp,1-T/2,c)
    corner(pair,1-T/2,T/4)
    corner(pair,c,1/(4*T))
    return T


def bernstein(F,d,c):
    """Exact power-to-Bernstein transform on [-1,c]^3 via polar forms."""
    n=d+1
    rows=[]
    for i in range(n):
        p = (1-X)**(d-i)*(1+X*c)**i
        rows.append([p[j]/comb(d,j) for j in range(n)])
    A = Matrix(n,n*n)
    for (i,j,k),coef in F.to_dict().items():
        assert max(i,j,k)<n
        A[i,j*n+k] = coef
    U,den = Matrix(rows).numer_denom()
    V,other = A.numer_denom()
    assert den>0 and other>0
    for _ in range(3):
        V=fmpz_mat(n,n*n,(U*V).transpose().entries())
    return V.entries()


def integer_upper(A,bits):
    scale = max(map(abs,A))
    assert scale>0
    upper = [int(-((-x<<bits)//scale)) for x in A]
    assert all((u-1)*scale < x<<bits <= u*scale for x,u in zip(A,upper))
    return upper


_temp = TemporaryDirectory()
@cache
def executable():
    target = Path(_temp.name)/'subdivide'
    subprocess.run(['c++','-O3','-std=c++20',HERE/'wide.cpp','-o',target],check=True)
    return target


def triples(poly,d,c):
    gram = 1+2*u*v*t-u*u-v*v-t*t
    F = integer_upper(bernstein(poly,d,c),124)
    G = integer_upper(bernstein(gram,2,c),88)
    data = ' '.join(map(str,[d+1]+F+G))
    result=subprocess.run([executable()],input=data,text=True,stdout=subprocess.PIPE,check=True)
    fields=result.stdout.split()
    assert len(fields)==6 and fields[0]=='PASS'
    names=('nonpositive','infeasible','multiplier','order')
    return dict(zip(names,map(int,fields[1:5]))),int(fields[5])


def source(n,filename):
    assert Path(filename).name==filename
    options = [RESEARCH/d/'caps'/filename for d in ('contact_layers_20261225','nested_counts_37_20261225')]
    options.append(SPRINT.parent/'bounds/caps'/filename)
    paths = [p for p in options if p.is_file()]
    assert len(paths)==1
    w = json.loads(paths[0].read_text())
    assert w['dim']==n
    return w


def gram(n,z):
    d = z['d_bv']
    assert z['dim']==n
    c, obj, pair, tri, diag, cross = build(z)
    stats,depth = triples(tri,d,c)
    print(n,d,'PSD and triples PASS',stats,'depth',depth,flush=True)
    # Strip the entire old harmonic vector from the bound and pair polynomial.
    a = list(map(entry,z['a']))
    return c, obj-1-sum(a), pair-1-sum(ak*gegen(n,j,X)/comb(n+j-3,j) for j,ak in enumerate(a,1)), diag, cross


def parse(w):
    n = w["n"]
    if "knots" not in w or "phi" not in w or "gegenbauer" not in w:
        tree = "compact_profiles_20261212" if n<=12 or n==16 else "two_shells_20261225"
        path = CERTS.parents[3]/"external/alexlegeartis_SpherePackings/research"/tree/f"certificates/d{n}.json"
        source = json.loads(path.read_text())
        assert source['dimension']==n
        w = {**source,**w}
    r,y,c,l,d = [list(map(Q,w[key])) for key in ('knots','phi','gegenbauer','between','long')]
    assert len(r)==len(y) and 0==r[0]<r[-1]<1 and y[0]==0
    assert len(d)==len(l)>=len(c)>1 and c[0]==1
    assert min(c)>=0 and min(d)>=0
    c.extend([Q(0)]*(len(l)-len(c)))
    assert all(a*z>=b*b for a,b,z in zip(c,l,d))
    r = [x+1 for x in r]
    assert all(a<b for a,b in zip(r,r[1:]))
    slopes = [(y[j+1]-y[j])/(r[j+1]-r[j]) for j in range(len(r)-1)]
    assert slopes==sorted(slopes) and slopes[0]>=0
    j = w['split']
    assert type(j) is int and 0<j<len(r)-1
    return (r,y,slopes,r[j]),(c,l,d)


def joint_terms(n,w,record,T):
    """Allocate the sign for a missing long opposite edge to one weighted cap."""
    from bisect import bisect_right
    k=record['power']
    assert k>0
    (R,Y,S,cut),(c,_,_)=parse(w)
    z,scale=(Q(record['joint'][key]) for key in ('cut','scale'))
    assert 0<z<1-T/2 and T<=cut and 2*(1-z)>R[-1] and scale>=0
    i=bisect_right(R,T)-1
    assert T*(Y[i]+S[i]*(T-R[i]))<=k*(T-1)
    A=sum(a*gegen(n,j,X)/comb(n+j-3,j) for j,a in enumerate(c))
    strictly_positive(-A,Q(-1),Q(1,2))
    return z,scale*A


def allowance(n,data,c,scale,a,power,params=None,root=None):
    high,b,p,diag,cross = data
    correction=False if params is None else params.get('correction',False)
    shift=Q(0) if params is None else Q(params.get('self_shift','0'))
    assert type(correction) is bool and 0<=shift<=1
    if shift:
        assert correction
        diag = diag+shift*cross
        strictly_positive(diag,Q(-1),c)
    assert scale>0 and min(a)>=0 and c<=high
    obj = 1+scale*b+sum(a)
    pair = 1+scale*p+sum(ak*gegen(n,j,X)/comb(n+j-3,j) for j,ak in enumerate(a,1))
    M = Q((10**6*obj).ceil(),10**6)
    assert 0<obj<=M and M-obj<Q(1,10**6)
    joint=None
    if params and 'joint' in params:
        joint=joint_terms(n,root,params,1/(2*(1-c)))
    use_diag=correction and not params.get('discard_diagonal',False)
    T=cyclic(c,pair,power,scale*diag if use_diag else None,joint)
    print(n,'cyclic pairs PASS','T',T,'M',M,'power',power,flush=True)
    return T,M,power


def corrected(n,p,T,L,q):
    """Check signs with and without the inner harmonic kernel, using exact radicals."""
    from math import isqrt
    from itertools import product
    assert 1<L<T and len(q)>1 and min(q)>=0
    f=p+sum(a*gegen(n,j,X)/comb(n+j-3,j) for j,a in enumerate(q))
    assert f(1)==p(1)+sum(q)
    strictly_positive(-f,Q(-1),1-T/(2*L))
    dp=f.derivative()
    strictly_positive(dp.derivative(),1-T/2,1-1/(2*T))
    strictly_positive(dp.derivative()-4*dp,1-T/2,1-1/(2*T))
    def upper(poly,a,b,d):
        assert a+b>d
        y=Q((a+b-d)**2)/(4*a*b)
        den=2**300
        num=isqrt(int((y*den**2).floor()))
        assert Q(num**2,den**2)<=y<Q((num+1)**2,den**2)
        even=sum(poly[i]*y**(i//2) for i in range(0,len(poly),2))
        odd=sum(poly[i]*y**(i//2) for i in range(1,len(poly),2))
        return even+odd*Q(num+(1 if odd>0 else 0),den)
    for h,interval in [(f,(1,L)),(p,(L,T))]:
        for a,b,d in product((1,L),(1,L),interval):
            assert upper(f,a,b,d)+upper(h,b,d,a)+upper(h,a,d,b)<0


def coupled(n,shells,data,costs):
    assert len(shells)==len(costs)>0
    bounds=[]
    weights=[]
    edges={}
    for i,s in enumerate(shells):
        k=s['base']
        assert type(k) is int and 0<=k<len(data)
        a=list(map(entry,s['a']))
        scale=hexexact(s['scale'])
        T,M,_=allowance(n,data[k],hexexact(s['s0_hex']),scale,a,0)
        assert not i or T>bounds[-1][0]
        if 'inner' in s:
            j=s['inner']
            assert type(j) is int and 0<=j<i
            L,B,_=bounds[j]
            q=list(map(Q,s['q']))
            p=1+scale*data[k][2]+sum(ak*gegen(n,l,X)/comb(n+l-3,l) for l,ak in enumerate(a,1))
            corrected(n,p,T,L,q)
            alpha=(2*q[0]*B-sum(q))/M
            H=(M*M-q[0]*B*B+B*sum(q))/M
            assert H>0 and alpha>=0
            edges[i]=(j,alpha)
            M=Q((H*10**6).ceil(),10**6)
        bounds.append((T,M,0))
        weights.append(Q(costs[i])/M)
    # Solve the triangular coefficient system and check the equality.
    assert min(weights)>=0
    z=weights.copy()
    for i in reversed(range(len(z))):
        assert z[i]>=0
        if i in edges:
            j,b=edges[i]
            z[j]-=b*z[i]
    actual=z.copy()
    for i,(j,b) in edges.items():
        actual[j]+=b*z[i]
    assert actual==weights
    print(n,'couplings PASS',len(edges),flush=True)
    return bounds


def charge(row,a,params,F0):
    T,M,k=row
    variance=params.get('variance',params.get('correction',False))
    assert type(variance) is bool
    shift=Q(params.get('self_shift','0'))
    gamma=(1+sum(a)+(2*shift-shift**2)*F0)/M if variance else Q(0)
    assert 0<=gamma<=1
    r=Q(params.get('tangent','1'))
    assert 2*r>1
    # Rewrite [(2r−1)q + gamma*q(1−q)] / (r² M) in the standard form.
    return T,M*r*r/(2*r-1),k,gamma/(2*r-1)


def check(n,w=None):
    if w is None:
        w=json.loads(path_for(n).read_text())
    assert w['n']==n and (w['caps'] or w.get('weighted'))
    bounds = []
    if 'shells' in w:
        data = [gram(n,z) for z in w['caps']]
        m=len(w['shells'])
        plain=coupled(n,w['shells'],data,w['costs'][:m]) if m else []
        bounds=[(*row,Q(0)) for row in plain]
        joint=[]
        assert len(w['costs'])==m+len(w.get('weighted',[]))
        for i,record in enumerate(w.get('weighted',[]),m):
            base=record['cap']
            original=gram(n,base)
            a=list(map(entry,base['a']))
            row=allowance(n,original,original[0],Q(1),a,record['power'],record,w)
            bounds.append(charge(row,a,record,original[3](1)))
            if 'joint' in record:
                D=Q(w['costs'][i])
                r=Q(record.get('tangent','1'))
                assert D>=0
                joint.append(Q(record['joint']['scale'])*D/(r*row[1])**2)
        if joint:
            B=sum(parse(w)[1][0])
            assert B**2*sum(joint)<=Q(w['C'])*Q(w['amplitude'])**2
            print(n,'joint angular budget PASS',len(joint),flush=True)
        return bounds
    else:
        powers=w.get('powers',[0]*len(w['caps']))
        assert len(w['caps'])==len(powers)
        for z,k in zip(w['caps'],powers):
            if 'source' in z or 'base' in z:
                base = z['base'] if 'base' in z else source(n,z['source'])
                scale,a = Q(z['scale']),list(map(Q,z['harmonics']))
            else:
                base = z
                scale,a = Q(1),list(map(entry,z['a']))
            data = gram(n,base)
            params=w if k else {}
            row=allowance(n,data,data[0],scale,a,k,params)
            bounds.append((row,charge(row,a,params,scale*data[3](1))))
    return [result for row,result in sorted(bounds)]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dims = dimensions(sys.argv[1:])
    assert dims
    for n in dims:
        check(n)
    print("PASS independent BV3 checks",dims)
