from links import mesh, os, run, np, x, sys

import contextlib, io


def calculate(w):
    T = mesh()
    i, paths, nc = w
    if i == 1:
        T[8] = -0.246
    if i == 2:
        T[8] = -0.246
        T[2] = 0.205
        T[3] = 0.135
    if i == 3:
        T = np.insert(T, 1, 0.4999)
    if i == 4:
        T = np.insert(T, 1, 0.499)
    if i == 5:
        T[8] = -0.246
        T = np.insert(T, 1, 0.4999)
    if i == 6:
        T[8] = -0.246
        T = np.insert(T, 1, 0.4999)
        T[3] = 0.205
        T[4] = 0.135
    os.environ["PATHS"] = str(int(paths == 2))
    with contextlib.redirect_stdout(io.StringIO()):
        A = run(T, 1 if paths else -1, nc, 1, 8, 0, 0, 0)
    print(
        w,
        1 - 550 * A.res.obj_val,
        A.res.status,
        "g",
        np.round([A.result[x(0, i)] for i in [0, 1]], 3),
        flush=True,
    )


if __name__ == "__main__":
    os.environ.update(HS="5", HD="4", PD="2")
    w = [(i, p, 0) for i in [0, 1, 2, 3, 4, 5, 6] for p in (0, 1, 2)]
    for task in w:
        if len(sys.argv) == 1 or str(task[0]) in sys.argv[1:]:
            calculate(task)
