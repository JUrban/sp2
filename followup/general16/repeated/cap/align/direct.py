from edges import *
import edges


def table(w, flags=0):
    out = []
    for d, l, h, K, M in profiles():
        if flags & 4 and d == 5 and l >= 0.5:
            K = min(K, 20)
        # The next two options test hypothetical improvements, not proven bounds.
        if flags & 8 and d == 6:
            K = min(K, 34)
        if flags & 16 and d == 7:
            K = min(K, 57)
        out.append((d, l, h, K, M))
    return out


def fast(w=32, grid=3, flags=4):
    edges.profiles2 = table
    rows, i, j, F, H, r, lab = edges.make(w, grid, flags)
    pick = [
        e
        for e, a in enumerate(lab)
        if a[0] in ("F", "P", "W", "R", "J") or (a == "Z" and flags & 1)
    ]
    H = H[pick]
    F = F[pick]
    r = r[pick]
    lab = [lab[e] for e in pick]
    n = len(rows)
    a = np.array([v[4] for v in rows])
    b = np.array([v[5] for v in rows])
    A = [F[:, -1]]
    B = [1]
    sel = i == j
    for _i in (a, b):
        for v in (a, b):
            A.extend(
                (
                    (
                        F[:, i[sel]] * v[j[sel]]
                        + F[:, j[sel]] * _i[i[sel]]
                        + 2 * H[:, sel] * _i[i[sel]] * v[j[sel]]
                    )
                    / (_i[i[sel]] + v[j[sel]])
                ).T
            )
            B.extend(np.ones(sel.sum()))
    for it in range(120):
        res = so.linprog(
            r,
            -np.array(A),
            -np.array(B),
            options={
                "threads": 1,
                "dual_feasibility_tolerance": 1e-10,
                "primal_feasibility_tolerance": 1e-10,
            },
        )
        if not res.success:
            print(res.message)
            return
        c = res.x
        y = c @ F - 1
        z = c @ H
        l = np.where(y >= 0, b, a)
        bad = (y[i] * l[j] + y[j] * l[i] + 2 * z * l[i] * l[j]) / (l[i] + l[j])
        e = int(np.argmin(bad))
        if it % 10 == 0 or bad[e] > -1e-9:
            print(it, "upper", res.fun, "worst", bad[e], rows[i[e]], rows[j[e]], flush=True)
        if bad[e] > -1.0e-9:
            break
        take = np.argpartition(bad, 32)[:32]
        q = take[bad[take] < -1.0e-9]
        A.extend(
            (
                (F[:, i[q]] * l[j[q]] + F[:, j[q]] * l[i[q]] + 2 * H[:, q] * l[i[q]] * l[j[q]])
                / (l[i[q]] + l[j[q]])
            ).T
        )
        B.extend(np.ones(len(q)))
    print([(a, round(x, 9)) for a, x in zip(lab, c) if x > 1.0e-10])
    print("isolate", c @ F[:, -1], flush=True)
    return rows, c, lab


if __name__ == "__main__":
    fast(*map(int, sys.argv[1:]))
