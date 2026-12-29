from opt import *
import argparse


def seeds():
    data = np.vstack([np.load(z)["y"] for z in ("grid.npz", "grid128.npz")])
    t = np.arange(-128, 65) / 128
    cap = np.array(
        [
            (z, h, 0.5)
            for z in t
            for h in (0.5, 0.5 - 1 / 256, 0.5 - 1 / 64, 0.5 - 1 / 16)
            if 1 + z * h >= z * z + h * h + 0.25 and z <= h
        ]
    )
    full = np.vstack([data, cap])
    return full[np.unique(full.round(5), axis=0, return_index=True)[1]]


def collect(fit, iz, anchors, r=128, k=550, depth=64, eps=0.00062):
    if os.getenv("EARLY"):
        grid = fit.grid(r, extra=np.arange(-75, -3) / 128)
        z = np.vstack([grid[:k, :3], anchors])
    else:
        grid = fit.grid(
            r,
            extra=np.unique(
                np.r_[
                    np.arange(-128, 65) / 128,
                    -1.0 / np.arange(2, 18),
                    0.5 - 1.0 / np.unique(fit.rules[fit.rules[:, 2] == 12, 3]),
                    np.linspace(0.483, 0.5, 9),
                ]
            ),
        )
        z = np.vstack([grid[: k + 110, :3], anchors])
    results = fit.refine(z, depth, eps)
    a = np.vstack([results[:, :3], grid[:85, :3]])
    v = fit.linear(a)
    return a, v


def unique(x, d=6):
    return x[np.sort(np.unique(x.round(d), axis=0, return_index=True)[1])]


def iterate(
    fit,
    x,
    path,
    count=15,
    step=0.08,
    kmax=11,
    margin=None,
    lim=425,
    aim=None,
    res=128,
    rate=0.98,
    resume=None,
):
    if resume is not None:
        from copy import deepcopy

        # Keep the factor rotations of the checkpoint. Recompute just the scaling.
        T = trans(deepcopy(fit), kmax)
    else:
        T = trans(fit, kmax)
    start = time.time()
    hist = []
    prior = [] if resume is None else resume["y"].argsort()[::-1][:lim]
    if resume is not None and margin is None:
        margin = -99.0
    for j in range(count):
        st = time.time()
        old = fit
        updated, info = update(old, x, T, step, iterations=5, limit=lim, prior=prior, floor=margin)
        if resume is not None:
            margin = max(margin - 0.22, min(margin + 0.17, info["t"] - 0.31))
            if info["err"] > 1:
                margin += 0.24
        if rate != 1:
            updated.b = old.b * (1 - rate) + rate * updated.b
            updated.fees = old.fees * (1 - rate) + rate * updated.fees
            updated.F = [a * (1 - rate) + b * rate for a, b in zip(old.F, updated.F)]
        y = info["y"]
        g = info["gap"] + info["nl"]
        rh = info["rhs"]
        wt = info["wt"]
        rank = y.argsort()[::-1]
        act = rank[: min(lim + 120, int((y > 1.0e-7).sum()) + 35)]
        hist.append(x[act])
        t1 = time.time()
        guard = unique(np.vstack([x[act[:290]], x[sel(x, g, 85, 4)]]), 4)
        r = [res, res + 40, res + 19, res + 64, res + 5, res + 96][j % 6]
        z, v = collect(
            updated,
            j,
            guard,
            r,
            360 if j % 4 else 550,
            53 if j >= 2 else 68,
            0.00046 * (0.57 if j % 2 else 1),
        )
        check = v.max()
        approx = info["t"]
        print(
            f"{j:3d} {time.time() - start:6.1f} dt {t1 - st:.2f} {step:.4f} {stats(info)} new {check:.4f} {np.round(z[v.argmax()], 5)}",
            flush=True,
        )
        fit = updated
        save(path + str(j), fit, x=x, z=z, v=v, **info)
        if aim is not None and check < aim and g.max() < aim:
            break
        a = x[sel(x, g, 690, 4)]
        nb = z[sel(z, v, 430, 4)]
        x = unique(np.vstack([x[act], nb, a, *hist[-3:-1]]))
        prior = np.arange(min(len(x), min(len(act), lim)))
    return fit, x


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("-s", type=int, default=7100)
    p.add_argument("-k", type=int, default=11)
    p.add_argument("-n", type=int, default=14)
    p.add_argument("-r", type=int, default=132)
    p.add_argument("-l", type=int, default=420)
    p.add_argument("-t", type=float, default=0.08)
    p.add_argument("-a", type=float)
    p.add_argument("-m", type=float)
    p.add_argument("-p", default="fit")
    p.add_argument("-u", type=float, default=1.0)
    p.add_argument(
        "--resume", action="store_true", help="reuse active cuts and vary the target margin"
    )
    p.add_argument("prev", nargs="?")
    v = p.parse_args()
    if v.prev:
        fit, x, data = read(v.prev, v.s)
        x = unique(np.vstack([x, data["z"]]))
    else:
        fit = newfit(v.s)
        x = seeds()
    if v.resume and not v.prev:
        p.error("--resume requires a starting fit")
    iterate(fit, x, v.p, v.n, v.t, v.k, v.m, v.l, v.a, v.r, v.u, data if v.resume else None)
