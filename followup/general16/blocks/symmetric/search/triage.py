from find import *
import itertools as it, time


def lp(m):
    q, s, A, M = make(m)
    I = s >= 4
    R = A / M
    o = linprog(
        -np.ones(sum(I)),
        -R[I, 1:].T,
        np.ones(len(q) - 1),
        bounds=(0, None),
        method="highs-ipm",
        options=dict(ipm_optimality_tolerance=1.0e-9),
    )
    if o.success:
        return 1 - o.fun
    return o.message


def allparts():
    for m in it.combinations_with_replacement(range(1, 14), 4):
        if sum(m) == 16:
            yield m


if __name__ == "__main__":
    for m in [(4, 4, 4, 4)] + list(allparts())[:-1]:
        t = time.perf_counter()
        z = lp(m)
        print(
            m,
            round(z, 6),
            math.prod(comb(k + 3, 3) + 3 * (k + 1) for k in m),
            round(time.perf_counter() - t, 2),
            flush=True,
        )
