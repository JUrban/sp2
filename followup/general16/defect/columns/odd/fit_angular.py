"""Discovery only, in millionths. The two comparison scripts check all signs and intervals."""

from pathlib import Path
import sys, json
import numpy as np
import cvxpy as cp

ann = Path(__file__).resolve().parents[4] / "solo16/annulus"
sys.path.insert(0, str(ann / "wide"))
from find_lines import gang, W, H, bj, hj, blich, gh

S = np.array([11.0, 13.0, 15.0])
g = gang(np.sqrt(4 / 5), 6)[2::2]
factors = np.r_[1, np.sqrt(bj[2:7:2] * hj[1:6:2]) * g]
r = np.arange(1.25, 4.01, 0.15)


def B(t, r):
    return np.nan_to_num(blich(np.sqrt(t), r))


def solve(K=6.0, tol=0.078, costwt=0.55, top=2200, depth=16):
    E = H(S) / B(S, 3.38)
    x = cp.Variable((3, 4))
    a, b = gh(S)
    f = 0.71 * a + b
    C = [
        x[:, 0] >= f + cp.multiply(E / (4 * K * 4320), cp.sum(cp.square(x[:, 1:]), axis=1)) + tol,
        cp.multiply(E, x[:, 0]) <= top,
        cp.abs(x[:, 1:]) <= 500,
    ]

    def row(s, u):
        if s not in S:
            return 0.0
        i = (s - 11) // 2
        w = gang(np.array(u) / (4 * np.sqrt(s)), 6)[..., ::2] * factors * (H(float(s)) * 1.0e6)
        return w @ x[int(i)]

    # scale all Q by 1.e6
    m = cp.Variable(nonneg=True)
    for a in [8, 10, 11, 12, 13, 14, 15]:
        for b in range(0, (2 if a == 8 else 4) + 1):
            t = lambda j: a + 4 * j * j + b * j
            if t(-1) < 10 and t(-1) % 2:
                continue
            if not any(t(j) in S for j in (-1, 0, 1)):
                continue
            val = sum(row(t(j), b + 8 * j) for j in (-1, 0, 1) if t(j) in S)
            cost = 0.275001 * sum(
                1.0e6 * H(float(t(j))) * W(abs(8 * j + b) / (2 * np.sqrt(t(j))))
                for j in [-3, -2, -1, 1, 2, 3]
                if t(j) >= 16
            )
            C.append(val + cost + 0.0002 <= (310 * m if a == 8 else 0))
    # Positive costs when endpoints arise, incl omitted site.
    l = cp.Variable(3, nonneg=True)
    for i, d in enumerate([4, 6, 8]):
        for s in [11, 13, 15]:
            val = row(s, s + 4 - d)
            if s + 4 - d > 4 * np.sqrt(s):
                continue
            if i == 0 and s == 11:
                C.append(val <= 24000)
            else:
                C.append(val <= [4200, 5000, 290][i] * l[i])
    aux = []
    gains = []
    for a, topcap in [(6, 5000), (8, 290)]:
        home = ann
        raw = json.loads(
            (home / ("segments/caps.json" if a == 6 else "paired/count.json")).read_text()
        )
        coef = np.array((raw[0] if a == 6 else raw), float) * 0.0001
        maj = cp.Variable(len(coef))
        s0 = np.r_[4, 6, 8, 10, 11, 12, 13, 14, 15, 16]
        t = np.r_[(a + 4 - s0) * 0.5, np.linspace((a + 4 - 16) * 0.5, -np.sqrt(4 * a), 140)]
        Z = gang(t / np.sqrt(4 * a), len(coef) - 1) * np.sqrt(coef)
        C.append(Z @ maj >= 0.0005)
        for i, s in enumerate(s0):
            if s in S:
                C.append(Z[i] @ maj >= row(s, s + 4 - a) / topcap + 0.0005)
        aux.append((maj, coef, a))
        gains.append(coef.sum() * (maj[0] + cp.norm(maj)) * topcap / 1.0e6 / 4320)
    near = cp.Variable(len(r), nonneg=True)
    far = cp.Variable(len(r), nonneg=True)
    tr = cp.Variable(len(r), nonneg=True)
    for a in range(10, 16):
        for u in range(-4, 5):
            s = a + 4 - u
            val = row(a, u)
            second = row(s, 8 - u)
            bd = 4320.0e6 * B(float(a), r)
            if s in S:
                C.append(2 * second <= bd @ near)
            if a in S:
                C.append(val <= bd @ near)
                C.append(val + 2 * second <= bd @ near)
            if s in S:
                C.append(second <= bd @ tr)
            if a in S:
                C.append(val <= bd @ tr)
                C.append(val + second <= bd @ tr)
        if a in S:
            u = np.linspace(-4 * np.sqrt(a), -4, 350)
            t = a + 4 + u
            C.append(row(a, u) <= 4320.0e6 * (B(float(a), r) @ near + B(t[:, None], r) @ far))
            if a > 12:
                C.append(
                    row(a, np.linspace(-min(4, a + 4 - depth), min(4, a + 4 - depth), 120))
                    <= 4320.0e6 * (B(float(a), r) @ tr)
                )
    # must enforce near for a low and previous s lying beyond 16
    for a in [11, 13, 15]:
        u = np.linspace(-4, min(a + 4 - depth, 4), 80)
        C.append(row(a, u) <= 4320.0e6 * B(float(a), r) @ near)
    # full line with only center visible and t+ and t- > 16
    for a in [13, 15]:
        if a + 4 >= depth:
            b = np.linspace(0, min(a + 4 - depth, 4), 300)
            t = lambda j: a + 4 * j * j + b * j
            cost = 0.275001 * sum(
                1.0e6 * H(t(j)) * W(np.abs(8 * j + b) / (2 * np.sqrt(t(j))))
                for j in [-3, -2, -1, 1, 2, 3]
            )
            C.append(row(a, b) + cost + 0.0002 <= 0.0)
    cost = (
        cp.sum(near + far + tr)
        + l[0] * 0.0084
        + gains[0]
        + 1.5 * gains[1]
        + 0.173
        + 0.015
        + costwt * m
    )
    prob = cp.Problem(cp.Minimize(cost), C)
    out = prob.solve(solver="CLARABEL", tol_gap_abs=1.0e-7, tol_feas=1.0e-9, max_threads=1)
    print("scaled cost", out, "marked fraction", m.value)
    data = {}
    for maj, coef, a0 in aux:
        y = maj.value * np.sqrt(coef)
        y[1::2] /= np.sqrt(4 * a0)
        data[str(a0)] = np.rint(y * 1e7).astype(int).tolist()
    poly = x.value * factors
    changes = np.array([0.0, 0.25, 0.5, 1.0])
    coef = np.linalg.solve(
        np.vander(changes, 4, increasing=True), gang(np.sqrt(changes), 6)[:, ::2]
    )
    mon = (poly @ coef.T) * (4 / S[:, None]) ** np.arange(4)
    data["Q"] = np.rint(mon * H(S)[:, None] * 1e14).astype(int).tolist()
    for n in (near, far, tr):
        print(r[n.value > 0.00001], n.value[n.value > 0.00001])
    return data


if __name__ == "__main__":
    Path("angular.json").write_text(json.dumps(solve()) + "\n")
