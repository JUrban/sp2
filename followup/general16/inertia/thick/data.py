"""Rational parameters. Spheres are indexed by squared lengths."""

from fractions import Fraction as Q
from math import comb, factorial


def scaled(ns, d=10**10):
    return [Q(v, d) for v in ns]


spheres = scaled(
    [
        22241172,
        22249155,
        35180129,
        35228196,
        43786697,
        43898027,
        55101994,
        55206786,
        69037683,
        69174469,
        83191619,
        83499318,
    ],
    10**7,
)
mass = [
    4415,
    2968,
    118086,
    28625,
    456293,
    59144,
    653014,
    3523794,
    12553746,
    8433270,
    38679385,
    41748009,
]
lower = [4410, 2964] + [Q(99, 100) * m for m in mass[2:]]
upper = [4418, 2972] + [Q(101, 100) * m for m in mass[2:]]
q = Q("2.22443812")
w = [1 - Q("6.9") * (s - q) for s in spheres[:2]]

# Gegenbauer and Laguerre coefficients, normalized to value one at 1 and 0 respectively.
P = scaled(
    [
        10000000000,
        136748298743,
        818592891842,
        3129124753421,
        8014448487145,
        14523537914353,
        18746697680162,
        16679512861900,
        8077886209576,
        4070812523,
        6473781099,
        1630587875284,
    ]
)
hi = scaled(
    [
        -821608975996,
        -6848391391650,
        -8297565326701,
        -1481235013722,
        4222790940440,
        2627159102673,
        -1769923972379,
        -2431060680530,
        -228068679231,
        1313322457243,
        316646931182,
        -336250492273,
        -488394800041,
    ]
)
lo = scaled(
    [
        2726721655435,
        1136627588876,
        -1718546391230,
        -919635705788,
        1149783780721,
        927395293243,
        -561851859156,
        -680203532559,
        307753532634,
        471583349366,
        -180004964391,
        -232191787656,
        147628943505,
    ]
)
rho = Q("0.0945")
lam = Q(".11")
levels = [4700, 260]
errors = [Q(".28"), Q(".20")]
sup = [151000, 25000]
threshold = Q("8.75")

# Round away from tangency in the physical sign constraints.
# The corrections in the two physical polynomials are -(t/25)^9 and +.001.
for i in range(10):
    hi[i] -= Q(comb(9, i) * factorial(16), factorial(7) * 50**9)
lo[0] += Q(1, 1000)

# Join both first spheres by a full band. The other ten intervals have width 2e-6.
left = Q("2.22410")
right = Q("2.22494")
mmin = 7380
mmax = 7388
