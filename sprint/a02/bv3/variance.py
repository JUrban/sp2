"""Average BV3 degree and occupied packing density with reciprocal weights."""
from pathlib import Path
import sys
import json
from tempfile import TemporaryDirectory
import subprocess

HERE=Path(__file__).resolve().parent
A19=HERE.parents[1]/'a19'/'bv3'
sys.path.insert(0,str(A19))
from strong_verifier import compile_checker, angular, ref, A09
from certificate import triple_input,Q,arb,ctx,number,polynomial,positive,dyad,approx
import trivar

def cap(w,n,exe,coeff):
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
    boxes=positive(-p,Q(-1),Q(1,2))
    N=Q((upper*10**6).ceil(),10**6)
    V=(1+sum(number(i) for i in w['a']))/N
    tris=trivar.check(w,coeff)
    print('cyclic PASS',n,'T',approx(T),'N',N,'V',approx(V),'coeff',coeff,
          boxes,'outer boxes',tris,'Bernstein coefficients',flush=True)
    return T,N,tuple(coeff),V

def radial(r, model, constraints):
    """Adapt a19's radial verifier, using allowance (q+V*q*(1-q))/N."""
    n = r['n']
    X, Y, j, outer, B, _ = model
    assert len(r['costs']) == len(constraints)
    paid = [(t, m, c, V, Q(cost)) for (t, m, c, V), cost in zip(constraints, r['costs'])]
    assert all(1 < t < 1+X[-1] and m > 0 and 0<=V<=1 and cost >= 0
               for t, m, c, V, cost in paid)
    amp, s, C = (Q(r[key]) for key in ('amplitude', 's0', 'C'))
    assert min(amp, s, C) > 0 and len(r['laguerre']) >= 2
    P, H = ref.base.polynomials(n, list(map(Q, r['laguerre'])))
    assert P(0) > 0 and H(0) > 0
    ref.base.ray(H, Q(0))
    ref.base.ray(-P, s*(1+X[-1]))
    checks = 0
    for i, (l, u, intercept, slope) in enumerate(ref.base.segments(X, Y)):
        a, b = (1, 1) if i < j else outer
        cuts = sorted({1+l, 1+u} | {t for t, *_ in paid if 1+l < t < 1+u})
        for lo, hi in zip(cuts, cuts[1:]):
            rates = [(arb(cost/(C*m)), c, V) for t, m, c, V, cost in paid if lo < t]
            def allowance(v):
                g = amp*(-intercept-slope*(v-1)).exp()
                h = (2*a-b*g)*g/B
                hp = -2*slope*g*(a-b*g)/B
                for d, c, V in rates:
                    R,Rp=arb(1),arb(0)
                    for idx,m in enumerate(c):
                        y=m*(v-1)**idx
                        R+=y*(v-1)
                        Rp+=(idx+1)*y
                    q=1/R
                    h += d*q*(1+V*(1-q))
                    hp -= d*q*q*Rp*(1+V*(1-2*q))
                return h,hp
            checks += ref.base.pair(P, s, C, allowance, lo, hi)
    total = P(0)+C+sum(D for *_, D in paid)
    den = arb(total/H(0))*(arb(s)/8)**(arb(n)/2)/(1+arb(n)/2).gamma()
    return den, checks

def verify(n,exe):
    w=json.loads((HERE/f'variance/d{n}.json').read_text())
    assert w['n']==n and not w.get('extra')
    assert not w['prior_counts'] and len(w['coeffs'])==len(w['caps'])
    constraints=sorted(cap(x,n,exe,c) for x,c in zip(w['caps'],w['coeffs']))
    model=angular(w)
    ctx.prec=768
    den,pairs=radial(w,model,constraints)
    old=ref.read(A09/f'certificates/d{n}.json')
    upper=ref.rational(w['upper'])
    assert 0<den<arb(upper) and upper<ref.rational(old['upper'])
    print(f'{n}D unrestricted density PASS < {w["upper"]} ({model[-1]} triangle boxes, {pairs} pair intervals and two rays)',flush=True)

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        for n in list(map(int,sys.argv[1:])) or [10,11,12]:
            verify(n,exe)
