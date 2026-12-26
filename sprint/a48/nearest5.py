"""Counts after deleting the union of two ten-site crosses in D5."""
from collections import Counter
from itertools import product

R = {x for x in product(range(-1,2),repeat=5) if x.count(0)==3}
D = {(0,)*5,(2,0,0,0,0),(-2,0,0,0,0)} | {x for x in R if x[0]}
losses = Counter(tuple(a+b for a,b in zip(x,r)) for x in D for r in R)
histogram = Counter(t for x,t in losses.items() if x not in D)
assert len(D)==19 and max(histogram)==5
print("Loss histogram", sorted(histogram.items()))

cube = {x+(0,) for x in product((0,1),repeat=4) if not sum(x)%2}
counts = Counter(tuple(a+b for a,b in zip(x,r)) for x in cube for r in R)
histogram = Counter(t for x,t in counts.items() if x not in cube)
assert len(cube)==8 and max(histogram)==4
print("Four-coordinate cube loss histogram", sorted(histogram.items()))
