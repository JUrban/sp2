"""Refit the harmonics and radial polynomial with existing and new cutoffs."""
from pathlib import Path
import argparse
import numpy as np
import json
import sys

HERE = Path(__file__).resolve().parent
A06 = HERE.parents[1] / "a06" / "bv3"
A19 = HERE.parents[1] / "a19" / "bv3"
sys.path[:0] = [str(A06), str(A19)]
import strong_verifier as sv
import weighted_fit as wf
from certificate import Q, dyad, number, polynomial
from shrink import Shrink
from export import encode

wf.HERE = HERE


def previous(n, resume=False):
    """Keep the original compact records, optionally with earlier local caps."""
    directory = HERE if resume else A06
    w = json.loads((directory / f'certificates/d{n}.json').read_text())
    sources = sv.bases(n)
    for h, k in zip(w['caps'], w.get('powers', [0]*len(w['caps']))):
        if "source" in h:
            assert k == 0
            c = json.loads(sources[h['source']].read_text())
            _, N = polynomial(dict(c, a=[]))
            m = 1 + Q(h['scale'])*(N-1) + sum(map(Q, h['harmonics']))
        elif resume:
            c = h
            _, m = polynomial(h)
        else:
            continue
        T = 1/(2*(1-dyad(float.fromhex(c['s0_hex']))))
        yield T, Q((10**6*m).ceil(), 10**6), k, h


def weighted(path, k=1):
    """Refit at power k and verify all signs, with nearby powers as fallback."""
    w = json.loads(Path(path).read_text())
    n = w['dim']
    m = Shrink(w)
    z = m.solve(m.c, power=k)
    assert z[0] > 0
    # Guard against a near-endpoint maximum missed by the sampled exchange.
    # This step is numerical only. cap() rechecks the full continuous interval.
    d = 2*m.d
    x = .75*np.cos(np.linspace(0, np.pi, d+1))-.25
    p = np.polynomial.Chebyshev.fit(x, 1 + m.raw(x)@z, d)
    r = p.deriv().roots()
    r = np.real(r[abs(r.imag)<1e-5])
    r = np.r_[-1, .5, r[(r>=-1)&(r<=.5)]]
    vmax = (1 + m.raw(r)@z).max()
    if vmax > -2e-7:
        assert vmax < .1
        z *= (1+1e-6)/(1-vmax)
    q = dict(w, a=[encode(dyad(x)) for x in z[1:]])
    scalar = dyad(z[0])
    for g in q['G']:
        g['entries'] = [[encode(scalar*number(e)) for e in row] for row in g['entries']]
    q['b'] = {key:encode(scalar*number(v)) for key,v in q['b'].items()}

    print('candidate', n, m.c, k, flush=True)
    for j in range(k, k+5):
        try:
            T, N = sv.cap(q, n, HERE / 'bv3', j)
            return T, N, j, q
        except AssertionError as e:
            if str(e) != 'triangle coefficients':
                raise
    raise AssertionError('no power found')


def main(n, paths, resume=False):
    if not (HERE / 'bv3').exists():
        sv.compile_checker(HERE / 'bv3')
    rows = list(previous(n, resume))
    for path in paths:
        name, _, power = path.partition('@')
        t = weighted(name, int(power or '1'))
        assert t[3]['dim'] == n
        rows.append(t)
    rows.sort(key=lambda t:t[:3])
    print([(float(t),float(m),k) for t,m,k,h in rows], flush=True)
    wf.promote(n, rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('n', type=int)
    parser.add_argument('paths', nargs='+')
    parser.add_argument('--resume', action='store_true')
    main(**vars(parser.parse_args()))
