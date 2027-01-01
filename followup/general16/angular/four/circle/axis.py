"""Low dimensional pair tests. Include bisectors in every degree and
differences as well in even degree. Axes can be combined in a single test."""

import numpy as np
from blocks import Array, grids
from extra import frames, moment
from search import Test
from supports import g
import os, sys


def axes(x, d, start=1):
    r = g(x, d, 16)
    w = g(0.0, d, 16)
    for k in range(start, d + 1):
        if k % 2:
            yield k, 0, r[k, 0, :, None, None]
        else:
            L = np.linalg.inv(np.linalg.cholesky([[1.0, w[k]], [w[k], 1.0]]))
            yield k, 0, L @ r[k].T.reshape(-1, 2, 2) @ L.T


def build(r, N, h, full, top):
    a = Test(r, N)
    if h >= 0:
        a.anchored(h)
    f = frames(r, N)
    moment(a, f, 0, 0, np.ones((len(f[0]), 1, 1)))
    if full:
        from scan import run

        for p, q, K in run(f[-1], full):
            moment(a, f, p, q, K)
    for p, q, K in axes(f[-1], top, full + 1):
        moment(a, f, p, q, K)
    return a


def solve(a):
    if os.getenv("DUAL"):
        from saddle import Dual as Normal
    else:
        from custom import Normal
    u = Normal(a)
    u.solve()
    a.check()
    if name := os.getenv("SAVE"):
        np.savez(name, t=a.r.t, q=a.q, N=a.N, rep=a.r.rep, x=u.x, z=u.z)


def main():
    key, N, h = map(int, sys.argv[1:4])
    t = grids[key]
    r = Array(t)
    r.summary()
    a = build(r, N, h, int(os.getenv("FULL", "0")), int(os.getenv("AXIS", "32")))
    solve(a)


if __name__ == "__main__":
    main()
