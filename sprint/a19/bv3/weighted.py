"""Rigorous cyclic sign and radial allowance with powers of squared distance."""
from certificate import X, check_pair, Q, arb, ctx, polynomial, positive, dyad, approx


def weighted_pair(w, k):
    assert type(k) is int and k >= 0
    if k == 0:
        return check_pair(w)
    p, obj = polynomial(w)
    c = dyad(float.fromhex(w['s0_hex']))
    T = 1/(2*(1-c))
    assert 1 < T < 2
    half = Q(1, 2)
    boxes = positive(-p, Q(-1), half)
    if k<=36:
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


def radial(r, model, constraints):
    """Adapt bounds/verify.radial, allowing several weights on the same cutoff."""
    from replay import ref
    n = r['n']
    X, Y, j, outer, B, _ = model
    assert len(r['costs']) == len(constraints)
    paid = [(t, m, k, Q(cost)) for (t, m, k), cost in zip(constraints, r['costs'])]
    assert all(1 < t < 1+X[-1] and m > 0 and k >= 0 and cost >= 0
               for t, m, k, cost in paid)
    amp, s, C = (Q(r[key]) for key in ('amplitude', 's0', 'C'))
    assert min(amp, s, C) > 0 and len(r['laguerre']) >= 2
    P, H = ref.base.polynomials(n, list(map(Q, r['laguerre'])))
    assert P(0) > 0 and H(0) > 0
    ref.base.ray(H, Q(0))
    ref.base.ray(-P, s*(1+X[-1]))
    checks = 0
    for i, (l, u, intercept, slope) in enumerate(ref.base.segments(X, Y)):
        a, b = (1, 1) if i < j else outer
        cuts = sorted({1+l, 1+u} | {t for t, _, _, _ in paid if 1+l < t < 1+u})
        for lo, hi in zip(cuts, cuts[1:]):
            rates = [(arb(cost/(C*m)), k) for t, m, k, cost in paid if lo < t]
            def allowance(v):
                g = amp*(-intercept-slope*(v-1)).exp()
                h = (2*a-b*g)*g/B
                hp = -2*slope*g*(a-b*g)/B
                for d, k in rates:
                    z = d*v**(-k)
                    h += z
                    hp -= k*z/v
                return h, hp
            checks += ref.base.pair(P, s, C, allowance, lo, hi)
    total = P(0)+C+sum(D for _, _, _, D in paid)
    den = arb(total/H(0))*(arb(s)/8)**(arb(n)/2)/(1+arb(n)/2).gamma()
    return den, checks
