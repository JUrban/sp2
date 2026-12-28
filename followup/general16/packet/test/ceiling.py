from theta import *


class Phase(Solve):
    def __init__(self, a, b, c, d=103, raw=False):
        super().__init__(d, raw)
        self.pa = a
        self.pb = b
        self.pc = c
        # model uses [lagrange...,jac,old]; replace last lag coefficient reserved using the same vector length
        self.obj[-2] = 0
        self.eq[-2] = 0
        self.qscale = 1.0e-6

    def row(self, j, x):
        M = super().row(j, x)
        if j == 2:
            M[:, -2] = 0
            return M
        z = x / 4
        taper = np.minimum(1, np.maximum(0, (90 - z) / 20))
        den = rows(self.d, x)[1]
        M[:, -2] = (
            self.qscale
            * np.exp(np.minimum(300, (2 - np.pi * self.pa) * z))
            * (self.pc + np.cos(np.pi * (self.pb * z + 0.02)))
            * taper
            / den
        )
        return M


def gain(task):
    a, b, c, d, raw = task
    model = Phase(a, b, c, d, raw)
    g = model.grid(10)
    try:
        for i in range(24):
            v = model.solve(g)
            sep = model.separate()
            vals = [w.max() for p, w in sep]
            if max(vals) < -model.eps * 0.1:
                break
            g = [np.unique(np.r_[x, p[w > -model.eps * 0.15]]) for x, (p, w) in zip(g, sep)]
        baseline = 0.025194131 if raw else 0.02242835163
        print(
            a,
            b,
            c,
            d,
            raw,
            "it",
            i,
            "v",
            round(v, 11),
            "percent",
            round((1 - v / baseline) * 100, 6),
            "coef",
            round(model.u[-2], 6),
            "diff",
            f"{max(vals):.3g}",
            flush=True,
        )
    except Exception as e:
        print(task, "ERR", e, flush=True)


if __name__ == "__main__":
    from multiprocessing import Pool

    tasks = [
        (a, b, c, 103, raw)
        for a, b, raw in [
            (0.10, 0.742, False),
            (0.15, 0.742, False),
            (0.175, 0.756, True),
            (0.25, 0.756, True),
        ]
        for c in [0.9, 0.65, 0.25, 0]
    ]
    with Pool(7) as p:
        p.map(gain, tasks)
