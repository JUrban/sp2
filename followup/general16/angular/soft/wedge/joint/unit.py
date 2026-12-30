"""Direct expansion of the unpriced part and export of the price list."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from polar import Q, x, y, u, read, gang, apply, dot, cheb, tpolar, output


def simple(data):
    attr, F, _, b, r = data
    N, d, l = attr[:3]
    assert attr == [534, 11, 13, 37, 10**16] and all(k <= 2 and j == 0 for _, _, k, j, _ in r)
    T = [w * Q(4, 3) - 1 for w in [x, y, u]]
    M = [cheb((3 * w + 1) * Q(1, 2), d) for w in T]
    # Keep these coefficient functions on the shortened products.
    # Projection and the zonal polynomial use the actual unit vectors.
    if sys.argv[-1] == "extended":
        T = [w * Q(2_000_001, 2_000_000) for w in T]
    ans = 0
    for i, t in enumerate(T):
        a, b1 = T[i - 2], T[i - 1]
        A = gang(t - a * b1, d, 14, (1 - a * a) * (1 - b1 * b1))
        ans += sum(Q(N - 2, N - 1) * g * apply(M[i - 2], M[i - 1], L) for g, L in zip(A, F))
        ans += sum(Q(1, N - 1) * (1 - t * t) ** k * apply(M[i], M[i], L) for k, L in enumerate(F))
        ans += dot(gang(t, l)[1:], b) + Q(1, N - 1) * sum(b)
    G = 1 - sum(t * t for t in T) + 2 * T[0] * T[1] * T[2]
    return ans, G


def export(file, out):
    data = read(file)
    F, G = simple(data)
    ds = list(map(int, F.degrees()))
    A = tpolar(F, ds)
    output(A, tpolar(G, ds), out, (data[0][0], len(data[-1])))
    with open(out, "a") as f:
        for m, i, k, j, g in data[-1]:
            print(m, i, k, int(g * 500 * 10**16), file=f)


if __name__ == "__main__":
    export(sys.argv[1], sys.argv[2])
