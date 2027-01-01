from multi import *


def gen(m, h):
    return [
        t
        for t in (F(i, m) for i in range(4 * m + 1, 16 * m + 1))
        if t >= h - 1.0e-10 or t in (F(6), F(8), F(10), F(12))
    ]


if __name__ == "__main__":
    m = int(sys.argv[1])
    cap = 12000
    for g in [6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 11.5]:
        d = gen(m, g)
        print(g, len(d), flush=True)
        for k, r in [(4, 2), (7, 3)]:
            obj = LP(d, r, k, degree=12, cap=cap)
            u = obj.solve("n", steps=6)
