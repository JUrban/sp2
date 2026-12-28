from forms import Forms, convert, L, H
from core import Q, lcm
from verify import Mat, transform, split
from itertools import product
import sys, time, numpy as np


def bounds(F, box):
    shape = tuple(max(k[i] for k in F.a) + 1 for i in range(3))
    n, m, d = shape
    data = [0] * (n * m * d)
    for (i, j, k), v in F.a.items():
        data[(i * m + j) * d + k] = v
    # Positive common denominator may be discarded, including the integer file scale.
    for width, (l, h) in zip(shape, box):
        t, c = transform(width - 1, l, h)
        A = Mat(width, len(data) // width, data)
        data = (t * A).transpose().entries()
    data = list(map(int, data))
    b = max(abs(min(data)), abs(max(data))).bit_length()
    if b <= 60:
        return np.array(data, dtype=np.int64).reshape(shape)
    r = [-((-v) >> (b - 60)) for v in data]
    assert min(r) >= -(1 << 60) and max(r) <= 1 << 60
    return np.array(r, dtype=np.int64).reshape(shape)


def near(C, box):
    # l(x)=k*x-d >=0 on the desired region
    k, d = C
    x = [c * l for c, (l, h) in zip(k, box)]
    y = [c * h for c, (l, h) in zip(k, box)]
    return sum(map(min, x, y)) - d, sum(map(max, x, y)) - d


def lift(a, box, C):
    k, d = C
    # Try adding nonnegative multiples of a linear inequality to the polynomial.
    pos = sum(t * l for t, (l, h) in zip(k, box)) - d
    dif = [Q(t * (h - l), n - 1) for t, (l, h), n in zip(k, box, a.shape)]
    scale = lcm(pos.denominator, *[s.denominator for s in dif])
    off = int(pos * scale)
    v = [int(t * scale) for t in dif]
    if abs(off) + sum(abs(t) * (n - 1) for t, n in zip(v, a.shape)) > 1 << 60:
        return False
    x, y, z = [t * np.arange(n, dtype=np.int64) for t, n in zip(v, a.shape)]
    q = off + x[:, None, None] + y[None, :, None] + z[None, None, :]
    I = a > 0
    if not I.any():
        return True
    b = q[I]
    if int(b.max()) >= 0:
        return False
    # k >= max ceil(a / (-q)) on positive entries
    c = -int((a[I] // b).min())
    J = q > 0
    return not J.any() or int((-a[J] // q[J]).min()) >= c


def cut(a, box, cuts, depth=0):
    if int(a.max()) <= 0:
        return 1
    for C in cuts:
        low, high = near(C, box)
        if high < 0:
            return 1
        if low < 0 and lift(a, box, C):
            return 1
    if depth > 90:
        raise RuntimeError(
            "unresolved", [(float(l), float(h)) for l, h in box], int(a.max()), int(a.min())
        )
    k = depth % 3
    l, h = box[k]
    m = (l + h) / 2
    total = 0
    for A, I in zip(split(a, k), [(l, m), (m, h)]):
        total += cut(A, box[:k] + (I,) + box[k + 1 :], cuts, depth + 1)
    return total


def region(t):
    x, y, z = (L, 1), (1, H), (H, 2)
    if t < 2:
        return ((x if t == 0 else y), y, (0, 1)), ([((1, 1, 0), H)] if t == 0 else [])
    if t == 2:
        return (x, y, y), [((1, 1, -1), 0), ((1, -1, 1), 0)]
    if t == 12:
        return (x, y, y), [((-1, -1, 1), 0)]
    if t == 3:
        return (y, y, y), []
    assert 4 <= t <= 8
    first = y if t in (4, 5, 7) else z
    a, b = y if t == 4 else z if t in (5, 6) else (2, 3)
    return (x, x, first), [((2, 2, -1), a), ((-2, -2, 1), -b)]


def run(F, t, mesh=4, full=False):
    st = time.time()
    A = convert(F.group(t))
    domain, cuts = region(t)

    def grid(pair):
        l, h = pair
        assert int((h - l) * mesh) == (h - l) * mesh
        return [(l + Q(i, mesh), l + Q(i + 1, mesh)) for i in range(int((h - l) * mesh))]

    roots = leaves = 0
    for box in product(*(grid(d) for d in domain)):
        if not full:
            if t not in (0, 2, 12) and box[1] < box[0]:
                continue
            if t in (2, 3) and box[2] < box[1]:
                continue
        if any(near(C, box)[1] < 0 for C in cuts):
            continue
        roots += 1
        v = bounds(A, box)
        leaves += cut(v, box, cuts)
    print("Pass", t, roots, leaves, round(time.time() - st, 2), flush=True)
    return leaves


if __name__ == "__main__":
    F = Forms(sys.argv[1])
    ids = [int(s) for s in sys.argv[2:] if not s.startswith("-")]
    if not ids:
        assert F.basic() > Q(42811995996, 10**10)
        F.diag()
        ids = [*range(9), 12]
    print(
        "Leaves",
        sum(run(F, t, 8 if "--fine" in sys.argv else 4, "--full" in sys.argv) for t in ids),
    )
