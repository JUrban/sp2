# Reducing the radius below two

08:30 UTC. In dimension sixteen put $a^2=157/40$. Every lattice of
minimum distance two should have volume at least sixteen even after
truncating its Voronoi cell at $a$.

* At covolume $D\le18$ the cell already lies inside the ball,
  since otherwise a second coset and scaling by $2/a$ would give
  a packing of volume per site at most $9(4/a^2)^8<10.48$.
  Use the earlier unrestricted bound.
* Above 18, contract along axes orthogonal to all shortest vectors of
  length exactly two until they span or the covolume decreases to 18.
  For spanning shortest vectors take successive shortest projections,
  orthogonalizing a lattice basis. All perpendicular lengths are at
  most two. Successive ratios are at least $\sqrt{3/4}$, also after
  sorting in decreasing order. Nearest-plane rounding bounds the
  truncated volume below by the intersection of the ball with the box
  of the perpendicular lengths.
* Shrink all its sides by a common factor to volume 18. The most
  unequal possible logarithmic lengths have half-sides one repeated
  five times, then $b(\sqrt{3/4})^j$ for $0\le j\le10$ with $b^2<.95$.
  Indeed the ratios to this list go from at most one to at least one.
  Intersecting with the centered ball gives least volume at this
  extreme by a two-coordinate slice calculation. Both integer checks
  leave over 0.1 volume to spare.

Thus the local lattice hypothesis need only see distances less than
$\sqrt{15.7}$. This includes the graph at range four without any
saturation assumption. The independent proof at radius eight via the
covering radius still works without the extra numerical estimates.
