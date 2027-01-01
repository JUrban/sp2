# Five-pairs with few common contacts

[Seven-page paper](caps.pdf) · [LaTeX](caps.tex) · [Rational arithmetic](check.py) · [Log](check.log)

**Density on the reciprocal Barnes–Wall grid.** A mean of at most 4.5 shared contacts per pair at squared distance five suffices for the sharp packing bound. In particular one may simply exclude triangles of squared sides 4, 4, 5. The actual condition caps each shared count at 37.5 and allows a further 0.27375 per pair at squared distance seven. It holds, for example, if 88% of the five-pairs have no common contact, with unrestricted numbers on the other 12%. The density conclusion uses [the full-grid polynomial](../torus/price.pdf). No bound on periods, number of phases or differences of phases is required.

**Local argument.** Put $h=4320-n_4$ at any grid point. A neighbor at squared distance five excludes thirty positions from the original Barnes–Wall contacts. At one missing position a harmonic bound in dimension fifteen counts the exclusions against the eight possible replacements. A pair with $t$ shared contacts consumes at least $(30-4t/5)_+/300$ of the total deficit $h$, additively over neighbors. There is also a simple sufficient condition on the number of contacts from other phases.

**Euclidean part.** The cap theorem on page 1 uses no grid. It counts projected mass from a portion of the ball of radius $\sqrt3$, taking account of the directional sum on a smaller cap. It permits arbitrary relative positions of the two populations. In passing to density we use the grid incidences and discrete inner products.

Run the optional arithmetic comparisons with Python 3.10+ and its standard library.

~~~sh
python3 -ISB check.py | diff -u check.log -
~~~

The [earlier pointwise calculation](../chord/README.md) gives a different lower bound on $t$ when both endpoints have very few missing contacts. Neither implies the hypothesis on the average for general occupancy.
