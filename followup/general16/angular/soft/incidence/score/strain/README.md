# Compression of the second shell

[Eight-page proof](compression.pdf) · [LaTeX](compression.tex) · [Weighted density test](../README.md)

Use squared distances and ordered sums. For $p=\ell^4$, $q=(\ell+\ell^3)/2$,
$\ell=(6-d)_+/2$, the test is
$\sum_{ij}p_{ij}(Q_{ij}-280)\le0$ with $Q_{ij}=\sum_k q_{ik}q_{jk}$.
Set diagonal entries to zero. This condition suffices for the sharp
density under either of the two distance rules in the parent paper.

* **One star.** A model is an antipodal spherical 7-design of 4320
  contact vectors of length two, with integral inner products and mutual
  separation at least two. For a quadratic form $m$ nonnegative on this
  model, the sum of the negative parts $[m(u-v)]_-$ over ordered pairs
  of product one is at most 1091 times the sum of $m(u)$. These chord
  directions integrate through degree six. This gives the first three
  moments of their normalized quadratic strains.
* **One affine strain.** For a periodic even reference with every star
  a model, take $m$ to give the change in squared length. The sum of
  inward changes at six is at most $303/20$ times the sum of stretches
  at four, or $1351/100$ for Barnes–Wall. The first-order threshold for
  the test is $140/9$. The test itself holds for squared metric error in
  operator norm up to $1/600$, or $1/120$ for Barnes–Wall.
* **Different choices at each site.** Suppose all squared distances
  below six lie in $A=[4,4.001]$ and $D=[5.99999,6)$. Join $A$ neighbors
  of the site by $A$ edges. Each site can qualify in any of three ways.
  An empty graph or mean degree at most 279 suffices. So does fitting a
  proper subset of a model within 0.01 in vector length error. For a
  whole fitted model require total compression on ordered $D$ chords
  between $A$ neighbors at most 1100 times the total stretch of the
  radial $A$ edges. An explicit sufficient affine approximation is in
  Corollary 5. The proof gives a margin in each case and allows a surface
  error when summing on balls.

The weighted count itself uses no sign rule on long distances. The
density application in Corollary 8 does need one. Neither the local
hypotheses nor the distance rules follow from density alone.

~~~sh
python -ISB constants.py | diff -u constants.log -
~~~

The [rational checks](constants.py) need only the Python standard
library.
