"""Rigorous cyclic sign and radial allowance with powers of squared distance."""
from certificate import X, check_pair, Q, arb, ctx, polynomial, positive, dyad, approx, number


def weighted_pair(w, k, correction=False, shift=Q(0)):
    assert 0<=shift<=1 and (not shift or correction)
    assert type(k) is int and k >= 0
    if correction: assert 0<k<=36
    if k == 0:
        return check_pair(w)
    if correction:
        p, obj, diagonal = polynomial(w,return_diagonal=True,shift=shift)
    else:
        p, obj = polynomial(w)
    c = dyad(float.fromhex(w['s0_hex']))
    T = 1/(2*(1-c))
    assert 1 < T < 2
    half = Q(1, 2)
    boxes = positive(-p, Q(-1), half)
    if correction:
        if shift: boxes+=positive(diagonal,Q(-1),c)
        from triangle import corrected_sign
        boxes+=corrected_sign(p,diagonal,k,T)
    elif k<=36:
        from triangle import certify
        boxes+=certify(p,k,T)
    else:
        H, rem = divmod(p - p(half), X - half)
        assert not rem
        for q in (H, H.derivative(), 4*k*H - (5*T-2)*H.derivative()):
            boxes += positive(q, 1-T/2, c)
    print('weighted cyclic pairs PASS', w['dim'], 'cap', approx(c), 'k', k,
          'endpoint', approx(obj), 'boxes', boxes, flush=True)
    return T, obj


def augment(constraints,caps,shift=Q(0)):
    assert len(constraints)==len(caps)
    result=[]
    for (t,m,k),cap in zip(constraints,caps):
        A=sum(number(a) for a in cap['a'])
        B=polynomial(cap)[1]-1-number(cap['b']['b00'])-A
        assert B>=0
        result.append((t,m,k,(1+A+(2*shift-shift**2)*B)/m))
    return result


def radial(r, model, constraints):
    """Adapt bounds/verify.radial, allowing several weights on the same cutoff."""
    from replay import ref
    n = r['n']
    X, Y, j, outer, B, _ = model
    assert len(r['costs']) == len(constraints)
    if r.get('correction',False):
        tangent=Q(r['tangent'])
        assert 2*tangent>1
    else:
        tangent=Q(1)
        constraints=[(*v,Q(0)) for v in constraints]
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
            rates = [(arb(cost/(C*m*tangent**2)), k, arb(g)) for t, m, k, g, cost in paid if lo < t]
            def allowance(v):
                g = amp*(-intercept-slope*(v-1)).exp()
                h = (2*a-b*g)*g/B
                hp = -2*slope*g*(a-b*g)/B
                for d, k, gamma in rates:
                    q = v**(-k)
                    h += d*q*(2*tangent-1+gamma*(1-q))
                    hp -= k*d*q*(2*tangent-1+gamma*(1-2*q))/v
                return h, hp
            checks += ref.base.pair(P, s, C, allowance, lo, hi)
    total = P(0)+C+sum(D for _, _, _, _, D in paid)
    den = arb(total/H(0))*(arb(s)/8)**(arb(n)/2)/(1+arb(n)/2).gamma()
    return den, checks
