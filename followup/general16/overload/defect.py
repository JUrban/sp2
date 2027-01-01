"""Count every vacancy affected by the two insertions, before any repetition."""

from suite import ROOT, Counter, decompose, io, np, redirect_stdout, runpy


def belongs(X):
    h = X[:, :1] % 2
    g = X[:, 8:9] % 2
    assert (X[:, :8] % 2 == h).all() and (X[:, 8:] % 2 == g).all()
    syn = np.bitwise_xor.reduce(((X // 2) % 2) * (16 + np.arange(16)), axis=1)
    return (h[:, 0] != g[:, 0]) & (syn == 8)


def edits():
    with redirect_stdout(io.StringIO()):
        P = np.asarray(runpy.run_path(ROOT / "integer/sections/twolayer/spill.py")["P"], np.int32)
    R = decompose()
    steps = [
        np.array([x + y for i in range(k + 1) for x in R[i] for y in R[k - i]], np.int32)
        for k in range(4)
    ]
    assert [len(x) for x in steps] == [1, 32, 992, 12672]
    assert np.all(belongs(P[2:])) and not np.any(belongs(P[:2]))
    assert belongs(steps[3]).sum() == 512 and not any(belongs(s).any() for s in steps[:3])
    D = []
    for x in P[:2]:
        assert not belongs(x + steps[1]).any() and not belongs(x + steps[3]).any()
        Z = x + steps[2]
        D.append(Z[belongs(Z)])
        assert len(D[-1]) == 32
        assert Counter((D[-1] ** 2).sum(1).tolist()) == {12: 16, 20: 16}
    D = np.unique(np.vstack(D), axis=0)
    assert len(D) == 63 and ((D**2).sum(1) == 12).sum() == 31
    return steps, P[:2], D


def main():
    S, A, D = edits()
    # Include the 512 self term. On the infinite starting grid the full score is
    # 512 everywhere. Only a finite set sees a nonzero change.
    V = np.vstack([D, A])
    U = np.vstack(S)
    Z = V[:, None, :] + U
    assert Z.min() >= -7 and Z.max() <= 8
    # Distinct nibble strings have distinct signed 64-bit patterns.
    b = (Z.astype(np.uint64) + np.uint64(7)) @ (
        np.uint64(1) << (4 * np.arange(16, dtype=np.uint64))
    )
    keys, j = np.unique(b.ravel(), return_inverse=True)
    total = np.zeros(len(keys), dtype=np.int64)
    w = np.repeat([512, 116, 16, 1], [len(s) for s in S])
    delta = np.where(np.arange(len(V)) < 63, -1, 1)[:, None] * w
    np.add.at(total, j, delta.ravel())
    assert total.sum() == -61 * 32768 and min(total) >= -512
    print("Surgery", len(A), "insertions", len(D), "deletions", "net", len(A) - len(D))
    values = np.arange(16, dtype=np.uint64)
    hits = ((keys[total > 0, None] >> (4 * values)) % 16).astype(np.int32) - 7
    print("Gains", len(hits), Counter(total[total > 0].tolist()))
    print("Losses", sum(total < 0), "total loss", -sum(total[total < 0]))
    assert hits.shape == (1, 16) and not hits.any() and total.max() == 1
    assert (total < 0).sum() == 685157
    print("First places with excess, doubled", hits[:4].tolist())


if __name__ == "__main__":
    main()
