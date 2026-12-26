"""Numerical radial LP with weighted Fekete interpolation."""

import argparse
import json
import math
import time
from fractions import Fraction
import numpy as np
from flint import arb, arb_mat, fmpq as Q, ctx
from scipy.special import roots_genlaguerre
from scipy.linalg import qr, solve_triangular, eigvalsh_tridiagonal
import highspy

from check import HERE, source_data, previous, power51


def zeros(k, alpha):
    if k <= 350:
        return roots_genlaguerre(k, alpha)[0]
    index = np.arange(1, k, dtype=float)
    return eigvalsh_tridiagonal(
        2*np.arange(k)+alpha+1,
        np.sqrt(index*(index+alpha)),
    )


def fekete(n, d, wall):
    """Maximize weighted Vandermonde by Newton, optionally fixing left endpoint."""
    nodes = zeros(d+1, n-3)
    if nodes[0] > wall:
        return nodes
    nodes = wall + np.r_[0, zeros(d, 1)]
    m = n/2-1
    for _ in range(50):
        u = nodes[1:]
        inv = 1/(u[:, None]-u[None, :]+np.eye(d))-np.eye(d)
        score = inv.sum(axis=1)+m/u+1/(u-wall)-0.5
        hessian = np.diag((inv**2).sum(axis=1)+m/u**2+1/(u-wall)**2)-inv**2
        step = np.linalg.solve(hessian, score)
        if max(abs(step)) < 1e-10:
            break
        while min(np.diff(nodes+np.r_[0, step])) <= 0:
            step /= 2
        nodes[1:] += step
    return nodes


def vector(n, d, t):
    x = arb(t)
    a = arb(n)/2
    p = [arb(1), 1-x/a]
    for j in range(1, d):
        p.append(((2*j+a-x)*p[-1]-j*p[-2])/(a+j))
    return p


def floats(A):
    return np.array(A.tolist(), dtype=float)


class Projector:
    """Map Laguerre coordinates to stabilized nodal evaluations."""

    def __init__(self, n, d, s, unit, debug=False):
        now = time.monotonic
        t0 = now()
        self.n = n
        self.d = d
        self.s = s
        self.unit = unit
        self.nodes = [fekete(n, d, t) for t in (s, 0.)]
        self.logs = []
        self.signs = []
        q = []
        for side, points in enumerate(self.nodes):
            diff = points[:, None]-points[None, :]+np.eye(d+1)
            w = (n/2-1)*np.log(points)-points/2-math.lgamma(n/2)-n/2*math.log(2)
            w += math.log(20 if side == 0 else 300/unit)
            self.logs.append(np.log(abs(diff)).sum(axis=1)+w)
            self.signs.append((-1.)**np.arange(d, -1, -1))
            for x, logw in zip(points, w):
                weight = arb(math.exp(logw)) if logw > -700 else arb(logw).exp()
                q.append([v*weight*(-1 if side and i%2 == 0 else 1) for i, v in enumerate(vector(n, d, x))])
        q.extend([[arb(1/unit)]*(d+1), [arb(-1)**i for i in range(d+1)]])
        a = arb_mat(q)
        # Try a square combination before QR. The solve is approximate,
        # since rigorous intervals are only needed during certificate replay.
        rng = np.random.default_rng(n*1000+d)
        R = arb_mat(rng.integers(0, 2, (d+1, len(q))).tolist())
        t1 = now()
        self.converter = (R*a).solve(arb_mat(np.eye(d+1, dtype=int).tolist()), algorithm="approx")
        t2 = now()
        raw = floats(a*self.converter)
        _, triangular = qr(raw, mode='economic')
        self.rotation = solve_triangular(triangular, np.eye(d+1))
        transformed = raw @ self.rotation
        self.initial = transformed[:-2].reshape(2, d+1, d+1)
        self.objective = transformed[-2]
        self.normalization = transformed[-1]
        if debug:
            print("Projected", t1-t0, t2-t1, now()-t2, np.max(abs(transformed)), np.linalg.norm(self.objective), np.linalg.norm(self.normalization), flush=True)

    def evaluate(self, pts, side):
        x = self.nodes[side]
        diff = pts[:, None]-x[None, :]
        idx = np.argmin(abs(diff), axis=1)
        fixed = np.abs(diff[np.arange(len(pts)), idx]) < 1e-10
        diff[fixed, idx[fixed]] = 1.
        weights = -np.log(abs(diff))-self.logs[side]
        norm = weights.max(axis=1)
        rows = np.exp(weights-norm[:, None])*np.sign(diff)*self.signs[side]
        rows *= np.prod(np.sign(diff), axis=1)[:, None]
        rows[fixed, :] = 0.
        rows[fixed, idx[fixed]] = 1.
        logfactor = norm+np.log(abs(diff)).sum(axis=1)
        w = (self.n/2-1)*np.log(np.maximum(pts, 1e-200))-pts/2-math.lgamma(self.n/2)-self.n/2*math.log(2)
        w += math.log(20 if side == 0 else 300/self.unit)
        logfactor[fixed] = -w[fixed]
        result = rows @ self.initial[side]
        bad = np.max(abs(result), axis=1) < 1e-3
        if bad.any():
            raw = arb_mat([[v*(-1 if side and i%2 == 0 else 1) for i, v in enumerate(vector(self.n, self.d, t))] for t in pts[bad]])
            precise = raw*self.converter
            for i, row in zip(np.flatnonzero(bad), precise.tolist()):
                scale = max(map(abs, row))
                result[i] = np.array([float(v/scale) for v in row]) @ self.rotation
                logfactor[i] = float(scale.log())
        return result, logfactor


def rat(x):
    return str(Fraction(x))


def ff(x):
    return float(Fraction(x))


def profile_cap(n, profile):
    if n == 51:
        source = power51.frozen()
        weight = Q(profile['kernel_weight'])
        y = power51.Matrix([[Q(v)] for v in profile['origin']])
        c0 = power51.Matrix([list(map(Q, row)) for row in source['B'][0]])
        power_cost = (y.transpose()*c0.inv()*y)[0, 0]/weight
        q = float(Q(source['q']))
        yy = np.array(list(map(ff, profile['origin'])))
        matrix = sum(ff(c)*np.array([list(map(ff, row)) for row in B]) for c, B in zip(source['co'], source['B']))
        matrix *= float(weight)/q**2

        def cap(v):
            beta = np.maximum(0, (19-13*v)/6)
            features = beta[:, None]**np.array(source['powers'])
            return -2*(features @ yy)/q/float(power_cost), ((features @ matrix)*features).sum(axis=1)/float(power_cost)
        return np.linspace(0, 6/13, 25), cap, power_cost
    c, x, f = [np.array(list(map(ff, profile[key]))) for key in ('gegenbauer', 'knots', 'phi')]
    split = profile.get('split', len(x))

    def cap(v):
        h = np.exp(-np.interp(v-1, x, f))
        h = np.where(v-1 >= x[-1]-1e-10, 0, h)
        a, b = 2*h/c.sum(), h*h/c.sum()
        if split < len(x):
            outer = v-1 > x[split]+1e-10
            a = np.where(outer, a*ff(profile['w'][0]), a)
            b = np.where(outer, b*ff(profile['k'])**2, b)
        return a, b
    return x, cap, None


class Model:
    """Linear programming master problem with X, Y, C as the last variables."""

    def __init__(self, P, margin, algorithm="simplex"):
        solver = highspy.Highs()
        size = P.d+4
        columns = np.arange(size, dtype=np.int32)
        for key, value in {
            'output_flag': False, 'threads': 1, 'presolve': 'off', 'solver': algorithm,
            'run_crossover': 'off', 'small_matrix_value': 1e-12,
            'dual_feasibility_tolerance': 1e-9, 'primal_feasibility_tolerance': 3e-10,
        }.items():
            solver.setOptionValue(key, value)
        solver.addVars(size, np.r_[np.full(size-3, -100.), 0., 0., 0.], np.full(size, 100.))
        solver.changeColsCost(size, columns, np.r_[P.objective, 0., 0., 1.])
        solver.addRow(1., 1., size-3, columns[:-3], P.normalization)
        solver.addRow(1e-10, math.inf, size-3, columns[:-3], P.objective)
        self.solver = solver
        self.columns = columns
        self.margin = margin

        for t in np.r_[np.linspace(.5, 2., 21), [1., 1.001, 1.002, 1.004, 1.008]]:
            self.tangent(1/t)

    def tangent(self, r):
        self.solver.addRow(-math.inf, 0., 3, self.columns[-3:], np.array([2*r, -r*r, -1.]))

    def update(self, rows):
        m, size = rows.shape
        solver = self.solver
        if m:
            solver.addRows(
                m, np.full(m, -np.inf), np.full(m, -self.margin), m*size,
                np.arange(0, m*size, size, dtype=np.int32), np.tile(self.columns, m), rows.ravel(),
            )
        solver.run()
        if solver.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            solver.setOptionValue("dual_feasibility_tolerance", 2.e-8)
            solver.setOptionValue("primal_feasibility_tolerance", 1.e-9)
            solver.clearSolver()
            solver.run()
            if solver.getModelStatus() != highspy.HighsModelStatus.kOptimal:
                raise ValueError(solver.getModelStatus())
        solution = solver.getSolution()
        stale = (2+np.flatnonzero(np.asarray(solution.row_value)[2:] < -max(1e-5, 100*self.margin))).astype(np.int32)
        model = solver.getLp()
        stale = stale[np.array(model.row_upper_)[stale] < 0.]
        solver.deleteRows(len(stale), stale)
        return np.array(solution.col_value)


def fit(n, d, s, margin=2e-8, debug=False, pure=False):
    """Propose a witness. Return an approximate ratio against the prior bound."""
    ctx.prec = 448 if d > 350 else 384 if d > 270 else 240
    source = source_data(n)
    upper = float(previous()[n])
    unit = upper*math.exp(math.lgamma(1+n/2)-n/2*math.log(s/8))
    P = Projector(n, d, s, unit, debug)
    x, cap, power_cost = profile_cap(n, source)
    edges = np.array([s]) if pure else (x+1)*s
    if not pure and 'split' in source and source['split'] < len(x):
        edges = np.sort(np.r_[edges, s*(1+x[source['split']]+2e-10)])

    def rows(points):
        both = np.zeros((len(points), d+4))
        for side, mask in enumerate((points >= s-1e-5, points < s-1e-5)):
            pts = abs(points[mask])
            result, logratio = P.evaluate(pts, side)
            both[mask, :-3] = result
            if side == 0 and not pure:
                v = pts/s
                a, b = cap(v)
                y = np.zeros(len(v))
                ok = (a != 0) | (b != 0)
                y[ok] = unit*np.exp(pts[ok]/2-logratio[ok])
                both[mask, -3] = -y*a
                both[mask, -2] = y*b
        return both/np.linalg.norm(both, axis=1, keepdims=True)
    total = time.monotonic()

    def grid(k):
        a, b = P.nodes

        def dense(x):
            return np.interp(np.arange(k*d+1)/k, np.arange(d+1), x)

        def tail(t):
            return np.r_[np.geomspace(t, 1.8*t, 4*k), np.geomspace(1.8*t, 1e6, 22)]
        return np.unique(np.r_[
            dense(a), -dense(b), np.linspace(edges[:-1], edges[1:], k*4).ravel(),
            np.linspace(s, s+12, 15*k), -np.linspace(0, b[0], 8), tail(a[-1]), -tail(b[-1]),
        ])

    samples = grid(12 if pure else 14)
    mesh = rows(samples)
    model = Model(P, margin)
    z = model.update(rows(grid(2 if pure else 3)))
    for k in range(60):
        v = mesh @ z
        idx = np.flatnonzero((v[:-2] < v[1:-1]) & (v[1:-1] >= v[2:]))+1
        idx = idx[samples[idx-1]*samples[idx+1] > 0]
        nearby = samples[idx].copy()
        delta = (samples[idx+1]-samples[idx-1])/2
        for _ in range(5):
            local = rows(np.r_[nearby-delta, nearby, nearby+delta]).reshape(3, len(idx), -1)
            left, center, right = local @ z
            curv = left+right-2*center
            shift = np.where(curv < 0, np.clip((left-right)/2/np.minimum(curv, -1e-50), -1, 1), 0)
            nearby += shift*delta
            delta *= .12
        cutters = rows(np.r_[nearby, samples[idx], edges, samples[0], samples[-1]])
        violations = cutters @ z
        if debug:
            print(k, np.max(violations), np.max(abs(z)), P.objective @ z[:-3]+z[-1], z[-3:], time.monotonic()-total, flush=True)
        if z[-2] > 0 and z[-3]**2 > z[-2]*(z[-1]+2.e-7):
            model.tangent(z[-3]/z[-2])
        elif max(violations) < -.2*margin:
            break
        z = model.update(cutters[violations >= -.5*margin])
    else:
        raise ValueError('iteration limit')
    actual = P.converter*arb_mat([[arb(v)] for v in P.rotation @ z[:-3]])
    coefficients = [Q((u.mid()*2**290).floor().unique_fmpz(), 2**290) for u in actual.entries()]
    X, Y = [Q(rat(unit*v)) for v in z[-3:-1]]
    if X == Y == 0:
        charge, amplitude = Q(0), Q(1)
    else:
        charge = X**2/Y
        amplitude = Y/X
    candidate = dict(
        dimension=n, s0=rat(s), C=str(charge), amplitude=str(amplitude),
        laguerre=list(map(str, coefficients)),
    )
    if n == 51:
        candidate.update(
            kernel_weight=str(Q(source['kernel_weight'])*Y/power_cost),
            origin=[str(Q(v)*X/power_cost) for v in source['origin']],
        )
    objective = float((sum(coefficients)+charge)/(sum(coefficients[::2])-sum(coefficients[1::2])))
    if debug:
        folder = HERE/'work'
        folder.mkdir(exist_ok=True)
        np.savez(folder/f"mesh{n}-{d}.npz", points=nearby, values=violations[:len(nearby)], z=z)
    return candidate, objective/unit


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimension", type=int)
    parser.add_argument("degree", type=int)
    parser.add_argument("scale", type=float)
    parser.add_argument("--pure", action="store_true", help="Omit the angular kernel")
    args = parser.parse_args()
    candidate, ratio = fit(args.dimension, args.degree, args.scale, debug=True, pure=args.pure)
    print("Estimated ratio", ratio)
    (HERE/'work'/'trial.json').write_text(json.dumps(candidate, indent=2)+'\n')
