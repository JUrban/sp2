"""Use the angular kernel's unused sign for BV3 pairs with missing long edge."""
from variance import *
from certificate import P, X, gegen
from triangle import certify,corrected_sign
from replay import kernel

def angular_poly(n,cc):
    return sum(a*g/g(1) for a,g in zip(cc,gegen(n,len(cc)-1)))

def triple_check(w,n,exe):
    path=Path(exe).with_suffix('.json')
    inp=json.loads(triple_input(w))
    # Only G blocks and b11 enter the three-variable inequality.
    # triple_input validates the actual B separately by exact arithmetic.
    inp["b"].update(b00=[float(2**72).hex(),0.0.hex()],b01=[(-1024.).hex(),0.0.hex()])
    path.write_text(json.dumps(inp)+"\n")
    result=subprocess.run([exe,'--cert',path],text=True,capture_output=True)
    s=result.stdout
    assert (result.returncode==0 and 'C11_INDEPENDENT_CHECK PASS' in s
            and f' dim={n} ' in s and 'exact_rational_ldlt_pd=PASS' in s
            and '3d_domain_T_le_0=PASS' in s),s+result.stderr
    print(s.splitlines()[1],s.splitlines()[2],sep='\n',flush=True)

def cap_joint(w,n,exe,k,scale,cut,cc,corrected=False):
    assert type(k) is int and k>=1
    assert w['dim']==n and type(w['dim']) is int
    triple_check(w,n,exe)
    p,upper=polynomial(w)
    T=1/(2*(1-dyad(float.fromhex(w['s0_hex']))))
    assert 1<T<2 and 0<cut<1-T/2 and scale>=0
    boxes=positive(-p-scale*angular_poly(n,cc),Q(-1),cut)
    boxes+=positive(-p,cut,Q(1,2))
    N=Q((upper*10**6).ceil(),10**6)
    V=(1+sum(number(i) for i in w['a']))/N
    assert type(corrected) is bool
    if corrected:
        tris=corrected_sign(p,trivar.diagonal(w),k,T)
    else:
        tris=certify(p,k,T)
    print('joint cyclic PASS',n,'T',approx(T),'N',N,'V',approx(V),'k',k,
          boxes,'outer boxes',tris,'Bernstein coefficients',flush=True)
    return T,N,k,V

def check_scale(w,model,row):
    X,Y,j,outer,B,_=model
    T,N,k,V=row
    C=Q(w['C'])
    D=Q(w['costs'][0])
    amp=Q(w['amplitude'])
    assert len(w['costs'])==1 and D>0 and T<=1+X[j]
    assert X[0]==Y[0]==0 and 2*Q(w['cut'])<1-X[-1]
    assert D*Q(w['scale'])*B**2<=C*amp**2*N**2
    for l,u,intercept,slope in ref.base.segments(X,Y):
        if l>=T-1: break
        t=min(u,T-1)
        assert T*(intercept+slope*t)<=k*t

def split_sign(p,f,k,T):
    """Subdivide the outer projective variable in a19's corrected transform."""
    from triangle import corrected_matrix,transform,Mat,Z,isqrt,comb
    d=max(p.degree(),f.degree())
    m=3*d+4*k
    D=4*d+6*k
    A=corrected_matrix(p,f,k)
    assert 1<T<2
    L=Mat([[comb(j,i) for j in range(m+1)] for i in range(m+1)])
    M=L*A*L.transpose()
    den=Z(2**16)
    num=Z(isqrt(int(T.p*den*den//T.q))+1)-den
    assert num>0 and (den+num)**2>T*den**2
    powers=[num**i*den**(D-i) for i in range(D+1)]
    C=Mat(D+1,m+1)
    for i in range(m+1):
        for j in range(m+1):
            if i+j>D: assert not M[i,j]
            else: C[i+j,i]=M[i,j]*powers[i+j]
    F=transform(D)*C*transform(m).transpose()
    R=Mat([[comb(j,i) for j in range(D+1)] for i in range(D+1)])
    for H in (transform(D),R):
        assert all(v<0 for v in (H*F).entries()), 'subdivided triangle coefficients'
    return 2*(D+1)*(m+1)

def mixed_band(w,model):
    """Certify a uniform negative angular sum near the shell boundary."""
    X,Y,j,outer,B,_=model
    n=w['n']
    a,b=(Q(115,1000),Q(139,1000)) if n==10 else (Q(144,1000),Q(164,1000))
    e=Q(1,2500)
    assert Q(115,1000)<=a<b<=Q(164,1000)
    assert X[-1]-(1-2*b)<=Q(165,1000)
    assert Q(22,100)<X[j]<1-2*b and 1-2*a<X[-1]<Q(886,1000)
    segments=list(ref.base.segments(X,Y))
    for l,u,intercept,slope in segments:
        if l<Q(22,100):assert slope<9
        if u>1-2*b:assert slope>14
    A=angular_poly(n,kernel(w)[-1])
    L=angular_poly(n,list(map(Q,w['between'])))
    assert A(a)<-e
    positive(-A.derivative(),a,b)
    for p in (L,L.derivative(),32*L-L.derivative()):
        positive(p,Q(59,100),Q(77,100))
    count=1024
    for i in range(count):
        x=a+(b-a)*i/count
        y=x+(b-a)/count
        t=1-2*y
        q=next(c+s*t for l,u,c,s in segments if l<=t<=u)
        root=(arb((1-x)/2)).sqrt()
        val=sum(arb(c)*root**k for k,c in enumerate(L.coeffs()))
        assert arb(A(x))+2*val*(-q).exp() < arb(-e)
    print('mixed band PASS',n,count,'intervals',flush=True)
    return a,b,e

def verify_pool(w,n,exe):
    assert w['n']==n and not w.get('extra') and not w['prior_counts']
    z,stop,delta=map(Q,(w['cut'],w['stop'],w['delta']))
    assert 0<z<stop<Q(1,2)
    assert w['pooled'] and len(w['pooled'])==len(w['costs'])
    rows=[];terms=[]
    for part,cost in zip(w['pooled'],w['costs']):
        cap,k,M=part['cap'],part['power'],Q(part['mass'])
        assert cap['dim']==n and type(k) is int and k>=1 and M>0 and Q(cost)>0
        triple_check(cap,n,exe)
        p,N,f=polynomial(cap,True)
        T=1/(2*(1-dyad(float.fromhex(cap['s0_hex']))))
        assert 1<T<2 and N>0
        A=1+sum(number(i) for i in cap['a'])
        rows.append((T,(2*M-N)/(M*M),k,A/(M*M)))
        terms.append((Q(cost)/(M*M),p,f))
        boxes=positive(-p,stop,Q(1,2))
        split=part.get('split_triangle',False)
        assert type(split) is bool
        tris=(split_sign if split else corrected_sign)(p,f,k,T)
        print('pooled cap PASS',n,'T',approx(T),'N',approx(N),'k',k,'M',approx(M),boxes,tris,flush=True)
    for a,b in zip(rows,rows[1:]):
        assert a[0]<=b[0] and a[2]>=b[2]
    T,k=rows[-1][0],rows[-1][2]
    assert stop<=1-T/2 and rows[0][2]<=2*k and 0<=delta<=1-rows[0][0]**(-k)
    model=angular(w)
    X,Y,j,outer,B,_=model
    assert T<=1+X[j] and X[0]==Y[0]==0 and 2*z<1-X[-1]
    for l,u,intercept,slope in ref.base.segments(X,Y):
        if l>=T-1: break
        t=min(u,T-1)
        assert T*(intercept+slope*t)<=k*t
    beta=Q(w['C'])*(Q(w['amplitude'])/B)**2
    charged=beta*angular_poly(n,kernel(w)[-1])
    band=w.get('mixed_band',False)
    assert type(band) is bool
    if band:
        a,b,e=mixed_band(w,model)
        assert z<a<b<stop
    for i in range(len(terms)):
        residue=sum(c*(p-(delta/2 if i else 0)*f) for c,p,f in terms[i:])
        boxes=positive(-residue-charged,Q(-1),z)
        if band:
            boxes+=positive(-residue,z,a)+positive(beta*e-residue,a,b)+positive(-residue,b,stop)
        else:
            boxes+=positive(-residue,z,stop)
        print('pooled sign PASS',n,'suffix',i,'boxes',boxes,flush=True)
    ctx.prec=768
    den,pairs=radial_joint(w,model,rows,pooled=True)
    return den,pairs,model

def verify_joint(n,exe):
    w=json.loads((HERE/f'joint/d{n}.json').read_text())
    assert w['n']==n and not w.get('extra') and not w['prior_counts']
    if "pooled" in w:
        den,pairs,model=verify_pool(w,n,exe)
    else:
        row=cap_joint(w['cap'],n,exe,w['power'],Q(w['scale']),Q(w['cut']),kernel(w)[-1],w.get('corrected',False))
        model=angular(w)
        ctx.prec=768
        check_scale(w,model,row)
        den,pairs=radial_joint(w,model,[row])
    upper=ref.rational(w['upper'])
    assert 0<den<arb(upper)
    print(f'{n}D unrestricted density PASS < {w["upper"]} ({model[-1]} triangle boxes, {pairs} pair intervals and two rays)',flush=True)

def radial_joint(r, model, constraints, pooled=False):
    """Adapt bounds/verify.radial, allowing several weights on the same cutoff."""
    from replay import ref
    n = r['n']
    X, Y, j, outer, B, _ = model
    assert len(r['costs']) == len(constraints)
    if not pooled:
        assert all(m>0 for _,m,_,_ in constraints)
        constraints=[(t,1/m,k,g/m) for t,m,k,g in constraints]
    paid = [(t, m, k, g, Q(cost)) for (t, m, k, g), cost in zip(constraints, r['costs'])]
    assert all(1 < t < 1+X[-1] and g >= 0 and k >= 0 and cost >= 0
               for t, m, k, g, cost in paid)
    amp, s, C = (Q(r[key]) for key in ('amplitude', 's0', 'C'))
    assert min(amp, s, C) > 0 and len(r['laguerre']) >= 2
    P, H = ref.base.polynomials(n, list(map(Q, r['laguerre'])))
    assert P(0) > 0 and H(0) > 0
    ref.base.ray(H, Q(0))
    ref.base.ray(-P, s*(1+X[-1]))
    checks = 0
    for i, (l, u, intercept, slope) in enumerate(ref.base.segments(X, Y)):
        a, b = (1, 1) if i < j else outer
        cuts = sorted({1+l, 1+u} | {t for t, _, _, _, _ in paid if 1+l < t < 1+u})
        for lo, hi in zip(cuts, cuts[1:]):
            rates = [(arb(cost*m/C), k, arb(cost*g/C)) for t, m, k, g, cost in paid if lo < t]
            def allowance(v):
                g = amp*(-intercept-slope*(v-1)).exp()
                h = (2*a-b*g)*g/B
                hp = -2*slope*g*(a-b*g)/B
                for d, k, gamma in rates:
                    z = v**(-k)
                    h += z*(d+gamma*(1-z))
                    hp -= k*z*(d+gamma*(1-2*z))/v
                return h, hp
            checks += ref.base.pair(P, s, C, allowance, lo, hi)
    total = P(0)+C+sum(D for _, _, _, _, D in paid)
    den = arb(total/H(0))*(arb(s)/8)**(arb(n)/2)/(1+arb(n)/2).gamma()
    return den, checks

if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        for n in list(map(int,sys.argv[1:])) or [9,10,11,12]:
            verify_joint(n,exe)
