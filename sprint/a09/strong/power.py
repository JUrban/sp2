"""Weighted BV3 transfer with deterministic harmonics and Bernoulli variance."""
from certificate import number, gegen
# Based on the a19 proof in sprint/a19/bv3/weighted.py at 7af0e0e.
from certificate import X, check_pair, Q, arb, ctx, polynomial, positive, dyad, approx


def weighted_pair(w, k, correction=False, joint=None, harmonics=None):
    assert type(k) is int and k >= 0
    if k == 0:
        return check_pair(w)
    p, obj, f = polynomial(w,return_diagonal=True)
    c = dyad(float.fromhex(w['s0_hex']))
    T = 1/(2*(1-c))
    assert 1 < T < 2
    half = Q(1, 2)
    if joint is None:
        boxes = positive(-p, Q(-1), half)
    else:
        cut,scale=Q(joint['cut']),Q(joint['scale'])
        assert harmonics and 0<cut<1-T/2 and scale>=0
        A=sum(a*g/g(1) for a,g in zip(harmonics,gegen(w['dim'],len(harmonics)-1)))
        boxes=positive(-p-scale*A,Q(-1),cut)+positive(-p,cut,half)
    if correction:
        from power_triangle import corrected_sign
        boxes+=corrected_sign(p,f,k,T)
    elif k<=36:
        from power_triangle import certify
        boxes+=certify(p,k,T)
    else:
        H, rem = divmod(p - p(half), X - half)
        assert not rem
        for q in (H, H.derivative(), 4*k*H - (5*T-2)*H.derivative()):
            boxes += positive(q, 1-T/2, c)
    print('weighted cyclic pairs PASS', w['dim'], 'cap', approx(c), 'k', k,
          'endpoint', approx(obj), 'boxes', boxes, flush=True)
    return T, obj


def weighted_caps(rows,n,exe,harmonics=None):
    from strong_verifier import triple,round_up
    out=[]
    for row in rows:
        assert set(row)-{'correction','joint'}=={'cap','power','variance'} and type(row['variance']) is bool
        assert type(row.get('correction',False)) is bool
        w,k=row['cap'],row['power']
        assert type(k) is int and k>0
        if 'joint' in row:
            assert set(row['joint'])=={'cut','scale'}
        triple(w,n,exe)
        t,M=round_up(*weighted_pair(w,k,row.get('correction',False),row.get('joint'),harmonics))
        g=(1+sum(map(number,w['a'])))/M if row['variance'] else Q(0)
        assert 0<=g<=1
        out.append((t,M,k,g))
    return out


def radial(r, model, constraints):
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
    rows=r.get('weighted',[])
    if any('joint' in entry for entry in rows):
        assert len(rows)<=len(paid) and X[0]==Y[0]==0
        total=Q(0)
        for row,(T,N,k,gamma,D) in zip(rows,paid[-len(rows):]):
            if 'joint' not in row:
                continue
            joint=row['joint']
            cut,scale=Q(joint['cut']),Q(joint['scale'])
            assert T<=1+X[j] and 2*cut<1-X[-1]
            total+=D*scale/N**2
            for l,u,intercept,slope in ref.base.segments(X,Y):
                if l>=T-1: break
                t=min(u,T-1)
                assert T*(intercept+slope*t)<=k*t
            print('joint angular sign PASS',n,'cut',float(cut),'scale',float(scale),flush=True)
        assert total*B**2<=C*amp**2
        print('angular compensation PASS',n,'used',float(total*B**2/(C*amp**2)),flush=True)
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
