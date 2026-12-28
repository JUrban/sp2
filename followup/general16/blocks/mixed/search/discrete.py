from pr1357 import *

for j in (0, 1):
    d = np.load("tilt" + str(j) + ".npz")["x"]
    for s in (10**15, 10**18, 10**21):
        G = [s] + [max(0, round(float(z) * s)) for z in d[:-1] / M[1:]]
        h = round(d[-1] * s)
        b = ~np.isin(P, [0, 3, 6, 9, 12, 15])
        a = np.isin(P, [[3, 12], [6, 9]][j])
        v = A.astype(object) @ G
        fee = (20 * b - a).astype(object)
        err = max((v + h * fee)[c >= 4])
        total = (v[0] - 4096 * s + 4095 * err) * 4096
        print(j, s, total / h, err / s)
        if 0 <= total < 2 * h:
            import json

            open(f"direct{j}.json", "w").write(json.dumps(G + [h]) + "\n")
            break
