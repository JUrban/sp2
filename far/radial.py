"""Numerical radial fitting with the Fourier normalization eliminated."""

from fractions import Fraction
from math import exp, lgamma, log

import highspy
import numpy as np
from flint import fmpq as Q, fmpq_mat
from scipy.linalg import qr


def laguerre(n, degree, argument):
    argument = np.asarray(argument, dtype=np.longdouble)
    polynomials = np.empty((degree + 1, len(argument)), dtype=np.longdouble)
    polynomials[0] = 1
    polynomials[1] = 1 - argument / (n / 2)
    for k in range(1, degree):
        a = n / 2
        polynomials[k + 1] = (
            (2 * k + a - argument) * polynomials[k] - k * polynomials[k - 1]
        ) / (k + a)
    return polynomials.T


def exchange_model(degree, margin, algorithm, moments):
    solver = highspy.Highs()
    size = degree + 1
    columns = np.arange(size, dtype=np.int32)
    for key, value in {
        "output_flag": False, "threads": 1, "presolve": "on", "solver": algorithm,
        "run_crossover": "off", "small_matrix_value": 1e-12,
        "dual_feasibility_tolerance": 1e-10, "primal_feasibility_tolerance": 1e-10,
    }.items():
        solver.setOptionValue(key, value)
    extra = 2 if moments else 1
    lower = np.r_[np.full(size - extra, -10000.0), np.zeros(extra)]
    solver.addVars(size, lower, np.full(size, 10000.0))
    objective = (
        np.r_[np.zeros(size - extra), np.ones(extra)]
        if moments
        else np.r_[1 - (-1.0) ** np.arange(1, degree + 1), 1.0]
    )
    solver.changeColsCost(size, columns, objective)

    def cut(rows):
        m = len(rows)
        solver.addRows(
            m, np.full(m, -np.inf), -margin - rows[:, 0], m * size,
            np.arange(0, m * size, size, dtype=np.int32),
            np.tile(columns, m), rows[:, 1:].ravel(),
        )
        solver.run()
        if solver.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            raise ValueError(solver.getModelStatus())
        solution = solver.getSolution()
        bounds = solver.getLp().row_upper_
        gap = np.asarray(bounds) - np.asarray(solution.row_value)
        stale = np.flatnonzero(gap > max(1e-5, margin * 100)).astype(np.int32)
        solver.deleteRows(len(stale), stale)
        return np.r_[1.0, solution.col_value]

    return cut


def fit(
    profile, scale, degree, margin=2e-8, algorithm="ipm", row_scale=1.0,
    moments=False, interpolation=False, moment_exponent=0.09, amplitude=1.0,
):
    """Find a candidate from sampled Fourier and physical inequalities."""
    n = profile["dimension"]
    c, x, f = [
        np.array([float(Fraction(t)) for t in profile[key]])
        for key in ("gegenbauer", "knots", "phi")
    ]
    edges = scale * (1 + x)
    log_normalization = log(c.sum())
    assert 0 < amplitude < 2
    log_amplitude = log(amplitude)
    sign = (-1.0) ** np.arange(degree + 1)
    moment_scale = exp(-moment_exponent * n)
    parity = np.arange(2, degree + 1) % 2

    def unconditioned_rows(points):
        u = np.abs(points)
        coefficients = laguerre(n, degree, u)
        fourier = points < scale - 0.01
        coefficients[fourier] *= -sign
        support = (~fourier) & (u < edges[-1] - 1e-10)
        right = np.zeros(len(u))
        phi = np.interp(u[support] / scale - 1, x, f)
        right[support] = np.exp(
            u[support] / 2 - phi - log_normalization + log_amplitude
            + np.log(2 - amplitude * np.exp(-phi))
        )
        if moments:
            constant = (coefficients[:, 0] - coefficients[:, 1]) / 2
            remaining = coefficients[:, 2:] - coefficients[:, parity]
            physical_at_zero = moment_scale * (coefficients[:, 0] + coefficients[:, 1]) / 2
            matrix = np.c_[constant, remaining, physical_at_zero, -moment_scale * right]
        else:
            coefficients[:, 1:] -= coefficients[:, :1] * sign[1:]
            matrix = np.c_[coefficients, -right]
        scaled = row_scale * matrix / np.max(abs(matrix), axis=1, keepdims=True)
        return np.asarray(scaled, dtype=np.float64)

    rim = 4 * degree + 2 * n + 40

    def grid(multiplier):
        tail = np.geomspace(rim, max(6400, 6 * rim), 65)
        return np.r_[
            edges, np.linspace(scale, scale + 4, 20 * multiplier, endpoint=False),
            np.linspace(np.sqrt(scale + 4), np.sqrt(rim), degree * multiplier, endpoint=False)**2,
            tail, -np.linspace(0, np.sqrt(rim), degree * multiplier, endpoint=False)**2, -tail,
        ]

    add = exchange_model(degree, margin, algorithm, moments)
    samples = np.unique(
        np.r_[grid(18), scale * (1 + np.linspace(0, x[-1], len(x) * 180 + 1))]
    )
    if interpolation:
        assert moments
        columns = unconditioned_rows(samples)[:, 1:degree]
        _, _, pivot = qr(columns.T, pivoting=True, mode="economic")
        selected = columns[pivot[:degree - 1]] / row_scale
        inverse = fmpq_mat(
            [[Q(str(Fraction(v))) for v in row] for row in selected]
        ).inv()
        inverse_float = np.array([
            [np.longdouble(str(v.numerator)) / np.longdouble(str(v.denominator))
             for v in row]
            for row in inverse.tolist()
        ], dtype=np.longdouble)

        def conditioned(matrix):
            change = matrix[:, 1:degree].astype(np.longdouble) @ inverse_float
            return np.c_[matrix[:, 0], np.asarray(change, dtype=np.float64), matrix[:, degree:]]

        def rows(points):
            return conditioned(unconditioned_rows(points))
    else:
        inverse = None

        def conditioned(matrix):
            return matrix

        rows = unconditioned_rows

    sample_rows = rows(samples)
    leading = degree - int(moments)
    leading_row = conditioned(-row_scale * np.eye(degree + 2)[leading:leading + 1])
    z = add(np.vstack([rows(grid(4)), leading_row]))
    for _ in range(28):
        values = sample_rows @ z
        indices = np.flatnonzero((values[1:-1] > values[:-2]) & (values[1:-1] >= values[2:])) + 1
        indices = indices[samples[indices - 1] * samples[indices + 1] > 0]
        nearby = samples[indices].copy()
        delta = (samples[indices + 1] - samples[indices - 1]) / 2
        for _ in range(4):
            local = rows(np.r_[nearby - delta, nearby, nearby + delta]).reshape(3, len(nearby), -1)
            p, r, q = (local @ z) / np.linalg.norm(local, axis=2)
            curvature = p + q - 2 * r
            turn = np.where(curvature < 0, np.clip(0.5 * (p - q) / np.minimum(curvature, -1e-50), -1, 1), 0)
            nearby += delta * turn
            delta *= 0.1
        cutters = rows(np.r_[nearby, samples[indices], edges, samples[-1], samples[0]])
        violations = cutters @ z
        if violations.max() < -margin * 0.25:
            break
        z = add(cutters[violations >= -margin * 0.55])
    else:
        raise ValueError("Radial exchange iteration limit")

    if moments:
        p = Fraction(moment_scale) * Fraction(z[-2])
        if inverse is None:
            tail_coefficients = list(map(Fraction, z[1:-2]))
        else:
            coordinates = fmpq_mat([[Q(str(Fraction(v)))] for v in z[1:-2]])
            grid = 1 << 90
            tail_coefficients = [
                Fraction(round(Fraction(str(row[0])) * grid), grid)
                for row in (inverse * coordinates).tolist()
            ]
        z0 = (1 + p) / 2 - sum(tail_coefficients[::2])
        z1 = (p - 1) / 2 - sum(tail_coefficients[1::2])
        coefficients = [z0, z1, *tail_coefficients]
        charge = Fraction(moment_scale) * Fraction(z[-1])
    else:
        tail_coefficients = list(map(Fraction, z[1:-1]))
        normalized_constant = 1 - sum((-1)**k * v for k, v in enumerate(tail_coefficients, 1))
        coefficients = [normalized_constant, *tail_coefficients]
        charge = Fraction(z[-1])
    estimate = exp(n / 2 * log(scale / 8) - lgamma(1 + n / 2)) * float(sum(coefficients) + charge)
    candidate = {
        **profile, "s0": str(Fraction(scale)), "C": str(charge),
        "laguerre": list(map(str, coefficients)),
    }
    if amplitude != 1:
        candidate["amplitude"] = str(Fraction(amplitude))
    return candidate, estimate
