from find import *
from itertools import permutations
import time, os
from functools import lru_cache


@lru_cache(None)
def matrices(m):
    q, s, A, M = make(m)
    P = []
    for p in permutations(range(4)):
        if tuple(m[i] for i in p) != m:
            continue
        P.append(np.ravel_multi_index(np.array(q)[:, p].T, np.array(m) + 2))
    return q, s, A, np.array(P)


def fit(m, mask, target, strict, gap=0.002):
    q, s, A, P = matrices(tuple(m))
    H = P[np.all(mask[P] == mask, axis=1)]
    rr = np.min(H, axis=0)
    sel = np.where(rr == np.arange(len(rr)))[0]
    V = sum(A[np.ix_(sel, a[sel])] for a in H)
    M = V[0].copy()
    mask = mask[sel]
    want = strict[sel] & mask
    L = sum(mask)
    n = len(sel) - 1
    T = V[mask, 1:] / M[1:]
    d = np.r_[np.zeros(n), np.ones(n + L)]
    C = sparse.hstack([sparse.vstack([-sparse.eye(n), sparse.csr_matrix(T)]), sparse.eye(n + L)])
    z = linprog(
        -d,
        C,
        np.r_[np.zeros(n), -np.ones(L)],
        np.r_[np.ones(n), np.zeros(n + L)][None, :],
        [target - 1],
        bounds=[(0, None)] * n + [(0, gap)] * n + [(gap / 10 if i else 0, gap) for i in want[mask]],
        options={"primal_feasibility_tolerance": 1.0e-9, "dual_feasibility_tolerance": 1.0e-9},
    )
    if not z.success:
        print("fail lp", m, len(sel), z.message, flush=True)
        return
    y = z.x[:n]
    ok = np.r_[True, y > gap * 0.001]
    close = 1 + T @ y > -gap * 0.001
    assert not np.any(want[mask][close])
    B = np.vstack([V[0].copy(), V[mask][close]])[:, ok]
    B[0, 0] -= target * M[0]
    print("rref", len(sel), B.shape, flush=True)
    U = fmpz_mat(B[:, ::-1].tolist())
    W, den, k = U.rref()
    rows = W.tolist()[:k]
    I = [next(i for i, t in enumerate(row) if t != 0) for row in rows]
    assert all(row[i] == den for row, i in zip(rows, I))
    ix = np.where(ok)[0][::-1].tolist()
    x = np.r_[1 / M[0], y / M[1:]]
    for pw in (16, 22, 28, 34, 40, 52):
        vals = [round((2**pw) * x[i]) for i in ix]
        g = [a * int(den) for a in vals]
        for j, i in enumerate(I):
            g[i] = int(g[i] - sum(a * b for a, b in zip(rows[j], vals)))
        if den < 0:
            g = [-v for v in g]
        if min(g) < 0:
            continue
        f = [0] * len(sel)
        for i, b in zip(ix, g):
            f[i] = b
        h = math.gcd(*f)
        if not h:
            continue
        f = [i // h for i in f]
        r = V.astype(object) @ f
        if not (
            f[0] > 0
            and r[0] == target * M[0] * f[0]
            and max(r[mask]) <= 0
            and max(r[want], default=-1) < 0
        ):
            continue
        acc = [0] * len(rr)
        for i, p in enumerate(sel):
            for j in H[:, p]:
                acc[j] += f[i]
        h = math.gcd(*acc)
        return [v // h for v in acc]
    print("round fail", m, flush=True)


def tasks():
    import planes, triage

    for m in triage.allparts():
        if m in [
            (4, 4, 4, 4),
            (2, 2, 6, 6),
            (2, 4, 4, 6),
            (1, 4, 4, 7),
            (3, 4, 4, 5),
            (1, 3, 4, 8),
            (2, 2, 4, 8),
            (1, 3, 5, 7),
        ]:
            continue
        s = make(m)[1]
        yield "".join(map(str, m)), m, s >= 4, 4096, np.zeros(len(s), bool)
    m = (4, 4, 4, 4)
    s = planes.c
    yield "even", m, (s >= 4) & (s % 2 == 0), 4096, np.zeros(len(s), bool)
    for r in (2, 3):
        for i, (T, count) in enumerate(planes.split(planes.allspaces(r))):
            small = planes.lprog(T) < 2048.1
            V = planes.valid(T if small else planes.perp(T))
            yield f"h{r}_{i}", m, V, 2048 if small else 4096, (s % 2 == 1)


if __name__ == "__main__":
    os.makedirs("fits", exist_ok=True)
    for j, (tag, m, mask, target, strict) in enumerate(tasks()):
        if j % int(sys.argv[2]) != int(sys.argv[1]):
            continue
        file = Path("fits") / (tag + ".json")
        if file.exists():
            continue
        print(tag, m, target, flush=True)
        t = time.perf_counter()
        ans = fit(m, mask, target, strict) or fit(m, mask, target, strict, 0.00002)
        print(tag, "done", ans is not None, round(time.perf_counter() - t, 2), flush=True)
        if ans:
            file.write_text(json.dumps([m, target, ans]) + "\n")
