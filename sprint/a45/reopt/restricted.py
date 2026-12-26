"""Marked comparisons with known intervals for the remaining middle sites."""
import hashlib
from common5 import Q, marks, radial, here, json


def verify_row(I, obj):
    """I lists the rows of the p most distant middle sites, nearest first."""
    assert tuple(sorted(I)) == I and all(0 <= j < len(marks) for j in I)
    i, n, p = radial.key(obj)
    assert i in I and p == len(I) and obj['m'] == p - 1
    assert (n, p) in radial.cases
    if p == 1:
        return radial.marked(obj)
    C, s, r, t, intercept = radial.readtest(obj)
    if n == 43:
        assert r <= 0
    if n == 0:
        assert r >= 0 and t >= 0
    if n == 44:
        assert r >= 0 and p == 2

    # The chosen incidence is removed exactly once, including at ties.
    indices = list(I)
    indices.remove(i)
    if p == 4:
        indices.extend(range(I[0]+1))

    lo, hi, j = marks[i][:3]
    a, b = Q(lo, 1000), Q(hi, 1000)
    radial.nonnegative(sum(radial.dot(c, radial.phi[j]) for c in C) - radial.D[j] - s, a, b)

    intervals = [('near', *radial.intervals(0))]
    for j in sorted(set(indices)):
        lo, hi, k = marks[j][:3]
        intervals.append(('middle', Q(lo, 1000), Q(hi, 1000), k))
    intervals.extend(('far', *radial.intervals(j)) for j in (5, 6))

    split = obj['split']
    assert 1 <= split <= 100
    boxes = 0
    for label, lo, hi, k in intervals:
        ps = [radial.dot(c, radial.phi[k]) for c in C]
        ps[0] -= radial.D[k]
        if label == 'near':
            ps[0] -= r + (radial.X-2)/50
        elif label == 'middle':
            ps[0] -= t
        for h in range(split):
            d, e = lo+(hi-lo)*h/split, lo+(hi-lo)*(h+1)/split
            top = radial.alpha(b, e)
            if label == 'near':
                bands = radial.bands(i, False)
            elif label == 'middle':
                bands = [(-1, Q(3,10), 0), (Q(3,10), Q(62,100), radial.pm)]
            else:
                bands = [(-1, top, 0)]
            last = -1
            for u, w, price in bands:
                assert u == last and u < w
                last = w
                if u < top:
                    polys = [ps[0]+Q(price*p, 10**6)] + ps[1:]
                    boxes += radial.positive_rows(polys, radial.G[:len(C)], d, e, u, min(w, top))
            assert last >= top
    val = (intercept+s+n*r+(p-1)*t)*10**6
    print('restricted', I, 'anchor', i, 'n', n, 'boxes', boxes, 'gain', float(val), flush=True)
    return val, r*10**6, t*10**6


def verify(path=here/'restricted.json'):
    data = path.read_bytes()
    print(path.name, hashlib.sha256(data).hexdigest())
    out = {}
    for rows, obj in json.loads(data):
        I = tuple(rows)
        i, n, p = radial.key(obj)
        out.setdefault((I, i, n), []).append(verify_row(I, obj))
    return out


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    verify()
