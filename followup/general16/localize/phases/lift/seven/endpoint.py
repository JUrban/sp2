from seven import *


def bits(f):
    return int.from_bytes(np.packbits(f, bitorder="little"), byteorder="little")


def tables():
    R = frames()
    Z = shells()
    all = np.array([v for s in types for v in Z[s]], dtype=np.int16)
    d2 = ((D - 2 * all) ** 2).sum(1)
    i = np.where((d2 == 24) | (d2 == 40))[0]
    E = all[i]
    H = (E @ R.reshape(-1, 16).T).reshape(-1, 135, 32)
    assert np.all((H == 8).sum(2) == 1)
    off = R[np.arange(135), H.argmax(axis=2)]
    actual = 2 * E[:, None, :] - off
    assert np.all((actual**2).sum(-1) == 32)
    L = ((D - actual) ** 2).sum(-1)
    allowed = (L >= 32) & (L != 40)
    bad = incidence()[:, i // 512]
    b = [0] * 256
    for j, s in enumerate(singular):
        b[s] = bits(allowed[:, j])
    p = {}
    for row, r in zip(planes, bad):
        B = bits(r)
        for x, y in product(row, row):
            if x != y:
                p[x, y] = B
    print("center and single blocker counts", len(i), Counter(a.bit_count() for a in b), flush=True)
    return p, b, E, actual, allowed


def endpoint(t, tab):
    p, b, E, actual, allowed = tab
    T = (0, h, *t)
    ban = 0
    for x, y, z in combinations(T, 3):
        ban |= p.get((x ^ y, x ^ z), 0)
    for end in (0, h):
        c = ban
        for s in t:
            c |= b[end ^ s]
        good = ((1 << len(E)) - 1) & ~c
        if good:
            i = (good & -good).bit_length() - 1
            return end, i
    return None


if __name__ == "__main__":
    tab = tables()
    if (log / "cases").exists():
        F = Counter()
        left = []
        for l in open(log / "cases"):
            a, b, c, n = map(int, l.split())
            v = endpoint((a, b, c), tab)
            if v is None:
                left.append(l)
            F[bool(v)] += n
        print(F, "remaining", len(left), left[:3])
        open(log / "left", "w").writelines(left)
