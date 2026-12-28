from pr1357 import *


def tryit(j):
    bad = ~np.isin(P, [0, 3, 6, 9, 12, 15])
    U = np.isin(P, [[3, 12], [6, 9]][j])
    h = 20 * bad - U
    mask = c >= 4
    C = np.column_stack([R[:, 1:], h])[mask]
    n = C.shape[1]
    obj = np.r_[np.zeros(n - 1), -1.0]
    v = linprog(
        obj,
        C,
        -np.ones(sum(mask)),
        np.r_[np.ones(n - 1), 0][None, :],
        [4095],
        bounds=(0, None),
        method="highs-ipm",
        options={"run_crossover": "off", "time_limit": 200.0},
    )
    print(j, v.message)
    if v.success:
        print(j, v.fun, min(v.slack), min(v.x), sum(v.x > 1.0e-6), sum(v.slack < 1.0e-6))
        np.savez("tilt" + str(j), x=v.x, slack=v.slack)


if __name__ == "__main__":
    tryit(int(sys.argv[1]))
