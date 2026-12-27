"""Lower bound for incongruent D-type stars based on three published tables."""

from fractions import Fraction
from math import ceil, factorial
from itertools import repeat

# Ostergard & Pottonen I, arXiv:0806.2513, Table I
orders = [
    (128, 11),
    (192, 5),
    (256, 105),
    (384, 9),
    (512, 377),
    (672, 2),
    (768, 19),
    (1024, 416),
    (1344, 1),
    (1536, 21),
    (1920, 1),
    (2048, 394),
    (2688, 1),
    (3072, 18),
    (4096, 298),
    (5376, 1),
    (6144, 23),
    (8192, 174),
    (10752, 2),
    (12288, 22),
    (16384, 103),
    (24576, 12),
    (32768, 47),
    (43008, 2),
    (49152, 18),
    (61440, 1),
    (65536, 33),
    (86016, 3),
    (98304, 12),
    (131072, 6),
    (196608, 6),
    (262144, 3),
    (344064, 1),
    (393216, 3),
    (524288, 2),
    (688128, 1),
    (786432, 2),
    (1572864, 3),
    (2359296, 1),
    (2752512, 1),
    (3145728, 1),
    (5505024, 2),
    (6291456, 1),
    (660602880, 1),
]
# Ostergard, Pottonen & Phelps II, arXiv:0903.2749, Table XI, row totals
kernels = [
    18,
    102 + 14,
    449 + 8,
    82 + 786 + 123,
    89 + 326 + 12,
    67 + 53,
    8 + 11 + 4,
    2 + 7 + 1,
    2,
    0,
    1,
]
# Kaski, Ostergard & Pottonen, doi:10.1016/j.jcta.2006.03.017
labeled = 14311959985625702400
# Ostergard & Pottonen I, sections IV and V
extendible = 15590
codes_even = 1397746513516953600

a = sorted(value for order, count in orders for value in repeat(order, count))
b = sorted(value for i, count in enumerate(kernels, 1) for value in repeat(2**i, count))
assert len(a) == len(b) == 2165
assert sum(Fraction(factorial(16) * 2**15, t) for t in a) == codes_even
weight = sum(Fraction(k, t) for k, t in zip(b, a))
simple = 4 * Fraction(codes_even, factorial(16) * 2**15) - Fraction(2 * 18, 128)
assert weight >= simple
# A fraction at least 138/143 of all labelings generates D16+ for each code.
eligible = Fraction(138, 143) * (labeled - extendible * factorial(16))
print("Checked totals for", len(a), "classes of codes.")
print("Simplified lower bound for nonextendible stars", ceil(eligible * simple))
print("Sum of ratios after sorting", weight)
print("Lower bound for nonextendible stars", ceil(eligible * weight))
print("Lower bound for stars", ceil(Fraction(138, 143) * labeled * weight))
