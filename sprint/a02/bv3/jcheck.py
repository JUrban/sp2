"""Use the angular kernel's unused sign for BV3 pairs with missing long edge."""
from variance import *
from certificate import P, X, gegen
from triangle import certify
from replay import kernel

def angular_poly(n,cc):
    return sum(a*g/g(1) for a,g in zip(cc,gegen(n,len(cc)-1)))

def cap_joint(w,n,exe,k,scale,cut,cc,corrected=False):
    assert isinstance(k,int) and k>=1
    assert w['dim']==n and type(w['dim']) is int
    path=Path(exe).with_suffix('.json')
    path.write_text(triple_input(w))
    result=subprocess.run([exe,'--cert',path],text=True,capture_output=True)
    s=result.stdout
    assert (result.returncode==0 and 'C11_INDEPENDENT_CHECK PASS' in s
            and f' dim={n} ' in s and 'exact_rational_ldlt_pd=PASS' in s
            and '3d_domain_T_le_0=PASS' in s),s+result.stderr
    print(s.splitlines()[1],s.splitlines()[2],sep='\n',flush=True)
    p,upper=polynomial(w)
    T=1/(2*(1-dyad(float.fromhex(w['s0_hex']))))
    assert 1<T<2 and 0<cut<1-T/2 and scale>=0
    boxes=positive(-p-scale*angular_poly(n,cc),Q(-1),cut)
    boxes+=positive(-p,cut,Q(1,2))
    N=Q((upper*10**6).ceil(),10**6)
    V=(1+sum(number(i) for i in w['a']))/N
    assert type(corrected) is bool
    if corrected:
        from triangle import corrected_sign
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

def verify_joint(n,exe):
    w=json.loads((HERE/f'joint/d{n}.json').read_text())
    assert w['n']==n and not w.get('extra') and not w['prior_counts']
    row=cap_joint(w['cap'],n,exe,w['power'],Q(w['scale']),Q(w['cut']),kernel(w)[-1],w.get('corrected',False))
    model=angular(w)
    ctx.prec=768
    check_scale(w,model,row)
    den,pairs=radial_joint(w,model,[row])
    upper=ref.rational(w['upper'])
    assert 0<den<arb(upper)
    print(f'{n}D unrestricted density PASS < {w["upper"]} ({model[-1]} triangle boxes, {pairs} pair intervals and two rays)',flush=True)
def radial_joint(r, model, constraints):
    """Adapt bounds/verify.radial, allowing several weights on the same cutoff."""
    from replay import ref
    n = r['n']
    X, Y, j, outer, B, _ = model
    assert len(r['costs']) == len(constraints)
    paid = [(t, m, k, g, Q(cost)) for (t, m, k, g), cost in zip(constraints, r['costs'])]
    assert all(1 < t < 1+X[-1] and m > 0 and k >= 0 and cost >= 0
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
            rates = [(arb(cost/(C*m)), k, arb(g)) for t, m, k, g, cost in paid if lo < t]
            def allowance(v):
                g = amp*(-intercept-slope*(v-1)).exp()
                h = (2*a-b*g)*g/B
                hp = -2*slope*g*(a-b*g)/B
                for d, k, gamma in rates:
                    z = v**(-k)
                    h += d*z*(1+gamma*(1-z))
                    hp -= k*d*z*(1+gamma*(1-2*z))/v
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
