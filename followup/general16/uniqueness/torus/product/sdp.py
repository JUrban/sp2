"""Explore the product graph by small positive semidefinite blocks."""

import argparse
import time
import numpy as np
from spaces import P, algebra, blocktype, color, generate, relation, tupletype

types = sorted(blocktype(0, 0, False))
loc = {c: i for i, c in enumerate(types)}
rsize = len(types)
scale = np.array([0.0035 ** (c[0] - 1) for c in types])
weights = np.array([1, 135**2, 2 * 120 * 135])


def extension_map():
    rel, codes, sizes, v, w = relation(0)
    ext = [np.unique(tupletype(x, y, P), return_counts=True) for x, y in zip(v, w)]
    ret = {}
    for i, code1 in enumerate(codes):
        for j, code2 in enumerate(codes):
            d = color(int(code1), int(code2))
            if d is None:
                continue
            y = np.zeros(rsize, dtype=int)
            for a, x1 in zip(*ext[i]):
                for b, x2 in zip(*ext[j]):
                    c = color(int(a), int(b))
                    if c is not None:
                        y[loc[c]] += x1 * x2
            assert y[loc[d]] == d[0]
            if d in ret:
                assert np.all(ret[d] == y)
            ret[d] = y
    assert len(ret) == 9
    return np.stack([ret[t] for t in types[:9]])


def blocks(withmarks=True):
    for marked in [False, True] if withmarks else [False]:
        for i, j, base in generate(marked):
            t = np.zeros((rsize, *next(iter(base.values())).shape))
            for key, mat in base.items():
                t[loc[key]] = mat
            t *= scale[:, None, None]
            for a, A in enumerate(algebra(i)):
                for b, B in enumerate(algebra(j)):
                    if i == j and b < a:
                        continue
                    p = A.shape[1] * B.shape[1]
                    m = np.einsum("tij,iac,jbd->tabcd", t, A, B, optimize=True).reshape(
                        rsize, p, p
                    )
                    assert np.max(abs(m - m.transpose(0, 2, 1))) < 1e-8
                    m = (m + m.transpose(0, 2, 1)) / 2
                    yield (marked, i, j, a, b), m


def restrict(m):
    # Remove universal null space, whiten the Gram sum
    f = m.reshape(-1, m.shape[2])
    e, v = np.linalg.eigh(f.T @ f)
    ok = e > max(1e-21, 1e-14 * e[-1])
    v = v[:, ok] / np.maximum(e[ok], 1e-26) ** 0.25
    return np.einsum("tij,ia,jb->tab", m, v, v, optimize=True)


def solve(args):
    import cvxpy as cp

    tm = time.monotonic()
    x = cp.Variable(rsize)
    model = [x >= 0, x[0] == 1]
    if args.fix:
        e = extension_map() * scale[None, :]
        model.append((e / scale[:9, None]) @ x == args.fix * x[:9])
    n = (weights * scale[:3]) @ x[:3]
    target = cp.Maximize(n)
    num = 0
    shapes = []
    for where, m in blocks(not args.squares):
        a = restrict(m)
        k = a.shape[-1]
        if not k:
            continue
        model.append(cp.reshape(a.reshape(rsize, -1).T @ x, (k, k), order="C") >> 0)
        shapes.append(k)
        num += 1
    print(
        "types",
        rsize,
        "blocks",
        num,
        "max",
        max(shapes),
        "sum2",
        sum(k * k for k in shapes),
        "t",
        round(time.monotonic() - tm, 2),
    )
    pr = cp.Problem(target, model)
    print("start", args)
    opts = (
        {"max_iter": 200, "tol_gap_rel": 1e-9, "tol_gap_abs": 1e-9, "tol_feas": 1e-9}
        if args.solver == "CLARABEL"
        else {}
    )
    pr.solve(solver=args.solver, verbose=args.verbose, **opts)
    print("result", pr.status, pr.value, "wall", round(time.monotonic() - tm, 2))
    if x.value is None:
        return
    print(
        "first",
        np.round(x.value[:9], 8),
        "scaled",
        np.round(x.value[:3] * scale[:3], 10),
    )
    if args.output:
        np.savez(args.output, x=x.value, y=x.value * scale)
    lows = []
    for where, m in blocks(True):
        a = restrict(m)
        if a.size:
            e = np.linalg.eigvalsh(np.einsum("tij,t->ij", a, x.value))
            lows.append((e[0], where))
    print("worst", sorted(lows)[:8])


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("-s", "--squares", action="store_true")
    p.add_argument("-f", "--fix", type=float)
    p.add_argument("-o", "--output")
    p.add_argument("--solver", default="CLARABEL")
    p.add_argument("-v", "--verbose", action="store_true")
    solve(p.parse_args())
