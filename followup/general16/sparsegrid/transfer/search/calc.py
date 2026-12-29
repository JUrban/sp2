from index import *

mode = int(sys.argv[1])
a = init(mode)
for var in a.files:
    globals()[var] = a[var]
N = len(z)


def make():
    acts = np.load("stab%d.npz" % mode)["A"]
    seen = np.zeros(n, bool)
    paths = np.full((n, 10), 255, dtype=np.uint8)
    length = np.zeros(n, np.uint8)
    q = list(R)
    seen[R] = True
    for j in q:
        for i, b in enumerate(acts[:, j]):
            if not seen[b]:
                seen[b] = True
                paths[b] = paths[j]
                paths[b, length[j]] = i
                length[b] = length[j] + 1
                q.append(int(b))
    inv = np.argsort(acts, axis=1).astype(np.int32)
    assert seen.all()
    uu, back = np.unique(z, return_inverse=True)
    print("making pair map", len(uu), int(length.max()), flush=True)
    M = np.lib.format.open_memmap(f"rel{mode}.npy", mode="w+", dtype=np.uint16, shape=(len(uu), n))
    for a, z0 in enumerate(uu):
        value = B[C[z0]].astype(np.uint16)
        for b in paths[z0, : length[z0]]:
            value = value[inv[b]]
        M[a] = value
    M.flush()
    np.save(f"back{mode}", back)
    assert (M[back, y] == adj).all()


def tables(i):
    M = np.load(f"rel{mode}.npy", mmap_mode="r")
    back = np.load(f"back{mode}.npy")
    l = off[i]
    r = off[i + 1]
    b = r - l
    cols = A[i] * N
    v = []
    ind = []
    ptr = [0]
    for zz in range(l, r):
        t0 = cols + M[back[zz]]
        t0 = np.sort(t0)
        ix = np.flatnonzero(np.r_[True, t0[1:] != t0[:-1], True])
        v.append(np.diff(ix).astype(np.int32))
        ind.append(t0[ix[:-1]].astype(np.int32))
        ptr.append(ptr[-1] + len(ix) - 1)
    Q = sp.csr_matrix((np.concatenate(v), np.concatenate(ind), ptr), shape=(b, b * N))
    print(mode, i, b, Q.nnz, "nnz", flush=True)
    sp.save_npz(f"Q{mode}-" + str(i), Q, compressed=False)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        make()
    for j in sys.argv[2:]:
        tables(int(j))
