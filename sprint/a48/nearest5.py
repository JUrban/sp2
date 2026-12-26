"""Counts after deleting the union of two ten-site crosses in D5."""
from collections import Counter
from itertools import product

R = {x for x in product(range(-1,2),repeat=5) if x.count(0)==3}
D = {(0,)*5,(2,0,0,0,0),(-2,0,0,0,0)} | {x for x in R if x[0]}
losses = Counter(tuple(a+b for a,b in zip(x,r)) for x in D for r in R)
histogram = Counter(t for x,t in losses.items() if x not in D)
assert len(D)==19 and max(histogram)==5
print("Loss histogram", sorted(histogram.items()))
