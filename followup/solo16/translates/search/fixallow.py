"""Explore the negative-cosine ridge missed by coarse discovery grids."""

from allow import *

old_separate = tripeak.separate


def separate(m, i, n):
    p, f = old_separate(m, i, n)
    if i != 9:
        return p, f
    grid = (
        np.array(
            np.meshgrid(
                np.linspace(0, 0.068, 15), np.linspace(0.36, 0.65, 22), np.linspace(0.21, 0.42, 14)
            )
        )
        .reshape(3, -1)
        .T
    )
    grid = np.vstack((grid, m.extra[i]))
    y = m.check2(grid, i)
    ii = np.argsort(y)[-320:]
    q, g = tripeak.sharpen(m, grid[ii].copy(), y[ii].copy(), i, steps=16)
    return np.vstack((p, q)), np.r_[f, g]


tripeak.separate = separate


class Refined(Allow):
    def separate2(self, g):
        self.extra = g[0]
        return super().separate2(g)


if __name__ == "__main__":
    beta, d, k, p, save = sys.argv[1:6]
    m = Refined(
        float(beta), int(d), int(k), int(p), int(os.getenv("NF", "4")), int(os.getenv("NZ", "3"))
    )
    run(m, save, int(os.getenv("IT", "16")))
