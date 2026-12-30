"""Rational data. Evaluate on ordinary numbers or polynomials."""

from fractions import Fraction as Q

ROOT = (
    10**14 - 100,
    1261142677954712,
    7387774762164972,
    27191375667119467,
    69960396822270015,
    132886282686547441,
    187428897848583889,
    193759523942617971,
    134893870868006196,
    50240835361581766,
    0,
    0,
    15883171702788672,
    10384811753115447,
)
H = {11: Q(858, 19), 12: Q(125, 2), 13: 104, 14: 210, 15: 576, 16: Q(8313780841, 10**6)}
T = {11: 34, 12: 41, 13: 94, 14: 208, 15: 570, 16: 6000}
ncap = {14: 352, 15: 1154}
alpha = Q(2, 25)


def s(d):
    return Q(1, 18 - d)


def c(d):
    return s(d) + (1 - s(d)) * alpha


def lower(d, t):
    a = s(d)
    if 11 <= d <= 13:
        b = (1 + a) / (1 + d * a)
        return (t - a) * (t + b) ** 2
    if d == 14:
        return (t + 1) * (t - a) * (t + a) ** 2
    if d == 15:
        return (3 * t - 1) * (119 * t * t + 68 * t + 5) ** 2
    raise ValueError


def support(d, t):
    if d == 14:
        return (t - c(d)) * (t + Q(561, 1000)) ** 2 * (t + Q(141, 1000)) ** 2
    if d == 15:
        return (t + 1) * (t - c(d)) * (t + Q(409, 1000)) ** 2 * (t + Q(13, 1000)) ** 2
    raise ValueError
