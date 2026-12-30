# Balancing the 72 shared contacts

[Twelve-page proof](motion.pdf) · [LaTeX](motion.tex) · [Earlier test](../README.md) · [Affine case](../strain/README.md)

For squared distance $4\le d\le6$ put $x=(d-4)/2$, $p=(1-x)^4$ and

$$ q=(1-x)(1-1.06x+0.64x^2-0.36x^3). $$

Set both weights to zero above six and on the matrix diagonal. Use
ordered sums and $Q_{ij}=\sum_k q_{ik}q_{jk}$. This $q$ is smaller than
the previous weight at every interior point.

* **An unrestricted inequality.** The angular comparison (1.4) bounds
  the first-annulus score on any finite packing. The test
  $\mathcal E=\sum p_{ij}(Q_{ij}-280)\le0$ then implies the sharp density
  if all squared distances lie in
  $[4,10]\cup[12,14]\cup[16,18]\cup\cdots$. The latter sign rule is
  additional. The mean test itself is open for arbitrary packings.
* **Independent motions.** At Barnes–Wall and the two families below,
  take any infinitesimal affine change plus arbitrary velocities
  periodic over any supercell, with nonnegative contact strains.
  Write $B$ for the sum of those strains in squared distance and $H$
  for the sum of negative parts of strains at six. We prove
  $H\le(320/9)B$ and
  $\dot{\mathcal E}=-576.8B+15.84H\le-13.6B$.
  The count holds for sufficiently close nonperiodic placements too.
  Equation (3.4) retains over 88% of the first-order volume loss in
  the signed transfer without any further local correction.
* **Mixed stars.** Theorem 4 is independent of a global correspondence.
  It permits arbitrary combinations of full and deficient stars with
  explicit tolerances. It only uses the balance test on common
  neighbors at certain squared distances just above six. It requires a
  gap between two narrow short-distance intervals. The unrestricted
  density bound does not follow from these hypotheses.
* **The 72-point geometry.** At squared length six the common contacts
  have centroid the midpoint. Their internal contact edges admit
  nonnegative symmetric weights giving radial equilibrium. This holds
  for any two linear extended binary Hamming codes in the integer and
  half-integer layers, with independent labelings. It also holds for
  any permutation of the 16 cosets in fixed $\sqrt2 E_8$ layers in
  the two factors. The proofs include nonlattice examples. They leave
  open general nonlinear codes and changing layer orientations.

## Reproduce the checks

From this directory use Python 3.10+ with NumPy, SciPy and python-flint,
and a C++17 compiler. Run with assertions enabled.

~~~sh
set -eo pipefail
bash verify.sh 8
cd ..
python -IB direct.py motion | diff -u motion.log -
python -ISB interpolate.py motion | diff -u motion-cross.log -
~~~

The first command covers all geometric tests. The last two test
the [angular certificate](../motion.txt) by independent arithmetic.
Its SHA-256 digest is
~~~
e8f0fa2619879a5ca2292382ab72c71032c278a4c360ca53b4df74f4287bcf2c
~~~

| Check | Coverage |
|---|---|
| [Orbit calculation](orbits.cpp) · [representatives](orbits.txt) | 3,374 orbits cover 64,864,800 normalized permutations on 15 positions. |
| [Positive weights](balance.py) · [log](balance.log) | Each of the 3,374 graphs passes an integer inverse residual test. Section 6 proves why the numerical proposals then imply positive exact solutions. |
| [Integer pairs](integer.py) · [log](integer.log) | The exceptional signed case reduces to an explicit stress on 820 edges. Also checks the first variations. |
| [Matchings](matching.py) · [data](matchings.txt) · [log](matching.log) | 99 representatives cover 135,135 matchings of 14 tetrahedra. Checks all 56 vector equations per representative by direct substitution. |
| [Mixed neighborhoods](mixed.py) · [log](mixed.log) | Rational constants in the local theorem, including the orientation factor when either endpoint may supply the balance. |
