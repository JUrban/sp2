"""Small PSD certificates and label support enumeration for t=24."""
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
from math import comb, isqrt
import json
from split_check import K

V = range(16)
GROUP = [tuple(sum(((x >> j) & 1) << i for i, j in enumerate(p)) ^ b for x in V)
         for p in permutations(range(4)) for b in V]


def sites(mask):
    return tuple(i for i in V if (mask >> i) & 1)


@lru_cache(None)
def canonical(x):
    return min(sum(1 << g[i] for i in x) for g in GROUP)


def automorphisms(s):
    return [tuple(s.index(g[x]) for x in s) for g in GROUP if all(g[x] in s for x in s)]


def bound(mask, rows):
    s = sites(mask)
    group = automorphisms(s)
    for p, w, v in rows:
        assert type(p) is int and 0 <= p <= 12 and type(w) is int and w >= 0
        assert len(v) == len(s) and all(type(y) is int for y in v)

    seen = set()
    diag, off = [], []
    for i, x in enumerate(s):
        for j, y in enumerate(s):
            if (i, j) in seen:
                continue
            orbit = {(g[i], g[j]) for g in group}
            seen.update(orbit)
            seen.update((b, a) for a, b in orbit)
            co = [0]*13
            for p, w, v in rows:
                co[p] += w*sum(v[g[i]]*v[g[j]] for g in group)
            for d in range(25):
                h = d+(x ^ y).bit_count()
                if h == 0 or (h >= 8 and h % 2 == 0):
                    z = sum(c*K(24, p, d) for p, c in enumerate(co))
                    (diag if h == 0 else off).append(z)
    assert max(off) < 0
    return 1+max(diag)//(-max(off))


def full(x):
    return tuple(i for i in V if all((i ^ j).bit_count() >= 2 for j in x))


def maximal_splits(available, raw=False):
    """Every disjoint pair extends to a maximal disjoint pair."""
    v = tuple(available)
    neigh = [sum(1 << j for j, y in enumerate(v) if (x ^ y).bit_count() < 2)
             for x in v]
    all_bits = 2**len(v)-1
    ban = [0]*(all_bits+1)
    for m in range(1, all_bits+1):
        bit = m & -m
        ban[m] = ban[m ^ bit] | neigh[bit.bit_length()-1]
    result = set()
    for x in range(all_bits+1):
        y = all_bits ^ ban[x]
        if x > y or x != (all_bits ^ ban[y]):
            continue
        def name(z):
            return canonical(tuple(v[i] for i in sites(z)))
        if raw:
            result.add(tuple(tuple(v[i] for i in sites(mask)) for mask in [x, y]))
        else:
            result.add(tuple(sorted((name(x), name(y)))))
    return sorted(result)



def small_checks():
    # Extended Golay size, odd covering and the forbidden-difference graph.
    for i in [0]+list(range(8, 25, 2)):
        p = sum(a*K(24, j, i) for j, a in enumerate([112,112,35,28,8,4,1]))
        assert p <= (112*4096 if i == 0 else 0)
    assert 4096*(24+comb(24, 3)) == 2**23
    assert 4096*(1+comb(24, 2)+comb(24, 4)//6) == 2**23
    assert (comb(24, 1)+comb(24, 3)) == 2*2**10
    assert {i for i in range(25) if K(24, 1, i)+K(24, 3, i) == 0} == {8,12,16}
    for m in range(3, 14, 2):
        a = sum(comb(m, i) for i in range(0, (m+1)//2, 2))
        assert min(a, 2**(m-1)-a)*2**(14-m) <= 3172
    # Character restrictions on six tetrads. Scale by 13*6*4^6.
    for profile in product(range(5), repeat=6):
        if not 1 <= sum(profile) <= 4:
            continue
        tetrads = sum((-1)**i for i in profile)
        if sum(i > 0 for i in profile) <= 3:
            transversal = 1
            for i in profile:
                transversal *= (4-2*i)
            assert abs(3*tetrads*4**6+60*transversal) <= 7*6*4**6
        else:
            assert tetrads == -2
            assert 3*2*4+10*6 <= 7*6*4


def neighbor_limit(a):
    # A safe upper rounding for the smaller root.
    discr = (120*a*a-4*49*4096*(4096-a))//120
    ell = (a-isqrt(discr)+1)//2
    assert ell*(a-ell)*120 >= 49*4096*(4096-a)
    return 4096-a+ell


def adjacent():
    data = json.loads(Path(__file__).with_name("adjacent.json").read_text())
    for j, x, y, z in data:
        assert all(type(u) is int for u in (j, x, y, z))
        assert 1 <= j <= 12 and x >= 0 and y >= 0 and x*y >= z*z

    def value(b, i):
        return sum(row[b]*K(24, row[0], i) for row in data)

    total = 3900*3500*2*max(value(3, i) for i in range(6, 25, 2))
    for b, m in [(1, 3900), (2, 3500)]:
        off = max(value(b, i) for i in range(8, 25, 2))
        total += (value(b, 0)+(m-1)*off)*(3900*3500//m)
    assert total < 0


def shared_checks(cap):
    # At two common labels at distance two the larger total, if the pair
    # exceeds 11000, is at least 5501. This gives a >= 3453.
    for a in range(3453, 4097):
        assert a+2048+neighbor_limit(a)+4096 <= 11000
    for second in (3, 15):
        worst = 0
        for X, Y in maximal_splits(full((0, second)), raw=True):
            for X0, Y0 in ((X, Y), (Y, X)):
                u, v = cap(canonical(X0)), cap(canonical(Y0))
                for label in (0, second):
                    near = sum((i ^ label).bit_count() == 2 for i in X0)
                    lower = (32769-u-v+1)//2
                    assert lower >= 5033
                    if second == 15:
                        assert lower+8192+6*(8192-lower) <= 32768
                    if lower <= 5120:
                        assert second == 15 and lower-1024 >= 3900
                        assert 2*5120+min(u, 3500*len(X0))+v <= 32768
                    for a in range(lower-2048, 4097):
                        bmax = 2048
                        lim = neighbor_limit(a)
                        total = a+bmax+min(u, near*lim+(len(X0)-near)*4096)
                        if second == 3:
                            total += 4096+lim+v
                        elif X0:
                            total += 6144+v
                        else:
                            # If either common total exceeds 6144 the case
                            # of two dense slices at the larger label applies.
                            bmin = lower-a
                            assert a > 3172 and bmin > 0
                            total += 6144+min(v, len(Y0)*(4096-bmin))
                        worst = max(worst, total)
                        assert total <= 32768
        print("Two common labels at distance", second.bit_count(),
              "bound in the large-slice case", worst)


def mixed_common():
    @lru_cache(None)
    def pairing(x):
        if not x:
            return 0
        val = 8192+pairing(x[1:])
        for j in range(1, len(x)):
            if (x[0] ^ x[j]).bit_count() == 2:
                val = min(val, 11000+pairing(x[1:j]+x[j+1:]))
        return val
    for mask in range(1, 2**16):
        if mask.bit_count() < 3:
            continue
        x = sites(mask)
        if len({i.bit_count() % 2 for i in x}) != 2:
            continue
        if all((i ^ j).bit_count() != 1 for i in x for j in x):
            assert pairing(x)+4096*len(full(x)) <= 32768


def dense_slices():
    # An extreme point of the edge relaxation is half-integral.
    universe = 2**16-1
    adj = [sum(1 << y for y in V if (x ^ y).bit_count() == 1) for x in V]
    two = [sum(1 << y for y in V if (x ^ y).bit_count() == 2) for x in V]
    ban, near = [0]*65536, [0]*65536
    for m in range(1, 65536):
        bit = m & -m
        b = bit.bit_length()-1
        ban[m] = ban[m ^ bit] | adj[b]
        near[m] = near[m ^ bit] | two[b]
    # At most 4 unit entries per stock, since each parity splits into
    # four antipodal pairs and one such pair accounts for all units there.
    independent = [(m, near[m]) for m in range(65536) if not m & near[m]]

    @lru_cache(None)
    def score(m):
        return max((m & ~n).bit_count()+h.bit_count() for h, n in independent if not h & ~m)

    for x in range(65536):
        y = universe ^ ban[x]
        # Close up to maximal supports without shrinking either.
        if x == universe ^ ban[y]:
            assert score(x)+score(y) <= 16


def same_parity(cap):
    # At a label of type A the larger slice has affine rank <= 13.
    for a in range(3000, 4097):
        assert a+neighbor_limit(a) <= 4096+855
    assert (4*4096)//3+4096 == 9557
    even = tuple(i for i in V if i.bit_count() % 2 == 0)
    # No type A. Split type B by which stock has the larger slice.
    limits = []
    for k in range(9):
        labels = {canonical(x) for x in combinations(even, k)}
        total = min(4096*k, max(map(cap, labels)))
        if k >= 5:
            total = min(total, (limits[4]-4*1024)*k//4)
        limits.append(total+1024*k)
    optimum = max(limits[x]+limits[y]+4096*(8-x-y)
                  for x in range(9) for y in range(9-x))
    print("Heavy labels with small second slice, caps", limits, "total", optimum)
    assert optimum <= 4*9557
    assert 4*5120+cap(279) <= 4*9557


def verify():
    table = json.loads(Path(__file__).with_name("supports.json").read_text())
    bounds = {int(m): bound(int(m), rows) for m, rows in table.items()}

    def cap(m):
        return min(4096*m.bit_count(), bounds.get(m, 32206))

    for common, limit in [((), 32768), ((0,), 26448), ((0, 3), 22247), ((0, 7), 16384)]:
        answers = [(cap(x)+cap(y), x, y) for x, y in maximal_splits(full(common))]
        print(common, "maximum combined exclusive count", max(answers))
        assert max(answers)[0] <= limit
    adjacent()
    small_checks()
    shared_checks(cap)
    mixed_common()
    dense_slices()
    same_parity(cap)
    assert cap(279) <= 15150  # label and its four neighbors
    assert 15150 + 6*8192 - 5*6320 <= 32768


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
