"""Independent check in an explicit basis of sqrt(2) times Barnes-Wall.
Requires python-flint. No tables or imports from extend.py.
"""

from flint import fmpz_mat
from math import isqrt, prod
from collections import Counter


def hnf(rows):
    a = fmpz_mat(rows).hnf().tolist()
    assert not any(any(x) for x in a[16:])
    u = a[:16]
    assert all(v[i] > 0 and not any(v[:i]) for i, v in enumerate(u))
    return u


# twice D16 and the five affine words generate the integer model.
XS = [[2 * int(i == j) - 2 * int(i == 15) for i in range(16)] for j in range(15)] + [[0] * 15 + [4]]
XS.extend([[(i >> k) & 1 for i in range(16)] for k in range(4)])
XS.append([1] * 16)
H = hnf(XS)
assert prod(x[i] for i, x in enumerate(H)) == 4096


def address(x):
    y = list(x)
    a = 0
    for i, b in enumerate(H):
        n, res = divmod(y[i], b[i])
        assert res == 0
        a += (n % 2) << i
        y = [v - n * w for v, w in zip(y, b)]
    assert not any(y)
    return a


def images(f):
    m = [address(f(h)) for h in H]
    a = [0]
    for v in m:
        a += [i ^ v for i in a]
    assert len(set(a)) == 65536
    return a


A = [
    images(lambda h: [h[i ^ 1] for i in range(16)]),
    images(lambda h: [h[i ^ ((i >> 1) & 1)] for i in range(16)]),
    images(lambda h: h[::2] + h[1::2]),
    images(lambda h: [-v if i < 4 else v for i, v in enumerate(h)]),
]


def short(a):
    # Enumerate x in this class by selecting the sixteen coefficients of H
    # with prescribed parity in the triangle x^2 < 32.
    def walk(i, y, k):
        if i == 16:
            yield y
            return
        b = H[i]
        p = (a >> i) & 1
        e = isqrt(k)
        for t in range((-e - y[i]) // b[i], (e - y[i]) // b[i] + 1):
            if t % 2 != p:
                continue
            u = y[i] + t * b[i]
            if u * u <= k:
                x = y[:i] + [v + t * w for v, w in zip(y[i:], b[i:])]
                yield from walk(i + 1, x, k - u * u)

    return list(walk(0, [0] * 16, 31))


def check():
    total = Counter()
    todo = set(range(1, 65536))
    while todo:
        a = min(todo)
        todo.remove(a)
        orbit = [a]
        for x in orbit:
            for z in A:
                y = z[x]
                if y in todo:
                    todo.remove(y)
                    orbit.append(y)
        S = short(a)
        assert S
        for u in S:
            assert address(u) == a
        diffs = [[y - x for x, y in zip(S[0], v)] for v in S]
        idx, r = divmod(int(fmpz_mat(hnf(diffs)).det()), 2**16 * 4096)
        assert not r
        norms = tuple(sorted(Counter(sum(v * v for v in x) for x in S).items()))
        dual = all(sum(x * y for x, y in zip(S[0], h)) % 4 == 0 for h in H)
        total[(norms, idx, dual)] += len(orbit)
    expect = {
        (((8, 2), (24, 280)), 2, False): 2160,
        (((12, 2), (20, 72), (28, 756)), 1, False): 30720,
        (((16, 16), (24, 256)), 1, False): 32400,
        (((16, 32),), 32, True): 135,
        (((24, 512),), 1, True): 120,
    }
    for key in sorted(total):
        print(key, total[key])
    assert total == expect
    print("All index and shell counts agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
