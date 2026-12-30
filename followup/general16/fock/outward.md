# An exact prescribed body force without a transport optimizer

07:59 UTC. First maximize cardinality in a large container. Then
maximize, for example, the sum of squared distances to a fixed location.
On all interior sites the first derivative must be strictly unfavorable
for any nonzero infinitesimal motion not shrinking contacts with the
remaining sites fixed. Indeed the straight motion still respects
separation and the second derivative of the objective is strictly
positive. Hence contact rows span all interior variables and support
a prescribed radial force with strictly positive edge weights. We
may use any strictly convex external field. Every cut of interior
sites has the prescribed total force in the interior of its cone of
contact normals. No thresholds above two are needed.

Taking a nonsingular minor with one column per interior freedom should
give several useful discrete conclusions.

* After fixing the boundary we have at least $n$ edges per remaining
  site on average or mean degree at least $2n$ up to surface terms.
  Any subset of the interior demands $n$ times its size in distinct
  incident edges.
* A basis should split into $n$ forests each connecting to the boundary,
  by expanding the determinant by coordinate columns. A different
  expansion by blocks of columns provides an orientation with $n$
  linearly independent outgoing directions per interior site.
* The forest assertion alone should persist in a stationary infinite
  optimal packing, by taking a local limit with the edge marks.
  Linear independence could be lost at the limit.

Look for a way to control the contact forces in the limit. In the
interior the exact body force may be changed by varying the external
field at the initial selection stage. In particular consider a flat
floor, free top and prescribed gravity.
