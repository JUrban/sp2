"""Integer boxes in a ball. Run with Python 3 and assertions enabled."""

from collections import Counter
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")

# Constants for the initial covolume and the comparison box.
D = 18
R2 = Q(157, 40)
U = Q(19, 20)
ratio2 = Q(3, 4)
assert Q(31415926, 10000000) ** 8 / factorial(8) > Q("0.022455192541221") * Q("10.48")
assert Q("10.48") * 2 * (R2 / 4) ** 8 > D
assert 4**16 * ratio2**66 < D**2 < 4**16 * U**11 * ratio2**55

# The box with squared half-widths w_i is at least as large coordinatewise
# as the target box, hence gives a lower bound for its fraction in the ball.
B = 1024
G = 256
cap = (R2.numerator * B) // R2.denominator
hist = [1]
for w in [Q(1)] * 5 + [U * ratio2**j for j in range(11)]:
    den = w.denominator * G * G
    cost = Counter((B * w.numerator * j * j + den - 1) // den for j in range(1, G + 1))
    nxt = [0] * (1 + min(cap, len(hist) - 1 + max(cost)))
    for i, count in enumerate(hist):
        for k, freq in cost.items():
            if k + i < len(nxt):
                nxt[k + i] += count * freq
    hist = nxt
good = sum(hist)
all_boxes = G**16
print("accepted", good, "of", all_boxes)
print("lower bound, millionths", 10**6 * good // all_boxes)
assert good * D > all_boxes * 16
print("Volume strictly above 16 for the case D >= 18")
