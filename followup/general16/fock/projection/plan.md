# Can the projection onto the sampled holomorphic space see separation?

December 31, 01:06 UTC. Consider a packing of density $\delta>a^d$
and a fixed complex structure. It should suffice to study periodic
packings with cubic period $L$ and integral $aL^2$. In that case
one can vary the sites generically within any separation slack.
After increasing the period if necessary, the number of sites per
period exceeds the dimension of every coherent fiber by at least $d$.
Expect the following conclusions, to be checked.

* The sampling operator from the coherent space has closed range
  and is one-to-one. The projection $B$ onto its range in site space
  is periodic up to magnetic phases. By weighting the samples by
  positive numbers constant on each orbit one should be able to
  make $B_{ii}=p=a^d/\delta$ for every site. This uses a log
  determinant with weights and the generic full rank of all
  square submatrices almost everywhere in the fiber variable.
* The range is invariant by multiplication by the antiholomorphic
  coordinates on an appropriate domain. Its metric differs from
  the continuous Fock metric by a bounded invertible periodic
  operator. An integration by parts in trace per cell should give
  the exact identity
  $$
     \frac{\sum_{i\text{ in one cell}}\sum_j
             |x_i-x_j|^2\,|B_{ij}|^2}{\sum_{i\text{ in one cell}} B_{ii}}
        =\frac{d}{\pi a}.
  $$
  This is the second moment of a probability measure with mass
  $p$ at zero, no other mass inside radius two and nonnegative
  Fourier transform. There is only one off-diagonal block for
  the commutator with a complex coordinate. A factor of two
  would give the wrong answer even in continuous space.
* The same calculation with modulations in place of coordinates
  should give a Fourier transform at least
  $\exp(-\pi|\xi|^2/a)$, via a determinant identity on the sampled
  space. The second moment alone looks too weak, giving a
  Blichfeldt-type inequality. Look for higher identities of the
  full matrix. Test the strength on actual possible projections,
  since a radial relaxation can lose most of the information.

The [polynomial site test](../kernel/README.md) already expresses
optimal density via projections having the right mean diagonal.
The new targets are pointwise balance and the moment identities.
## Direct construction without an infinite operator

01:09 UTC. Use $m=aL^2\in\mathbb N$, $D=m^d$, $N\ge D+d$ points
$x_i$ in the period cell, and ordinary products $f_r$ of degree
$m$ theta sections. Write
$$
  Y_{ir}(z)=\sqrt{w_i}\,e^{-\pi a(|x_i|^2/2+x_i^* z)} f_r(z+x_i).
$$
This is holomorphic in $z$ and the projection $P(z)$ on its columns
is periodic up to a diagonal unitary for shifts by $L/m$ in
each real direction. Generic positions give full rank at every
$z$, by dimension on the incidence set of a section vanishing at
all the shifted points. The constant weights $w_i$ can be chosen by
minimizing an integral of a log determinant. The zero Fourier
coefficient on each diagonal is then $p=D/N$.

The entries have frequencies $aJr$ up to sign, with $r$ the
actual displacements. Use
$\partial P=(I-P)\partial P\,P$ to prove the moment formulas
and all the vanishing holomorphic moments at each site. For the
Fourier lower bound take the normalized determinant of
$Y(z-h/2)^*Y(z+h/2)$. This is an imaginary translate of the
analytic continuation of the normalized diagonal determinant.
The average of log modulus over the real torus can only increase
by subharmonicity and conjugation symmetry. The arithmetic and
geometric means on the principal angles give the claimed bound.
This bypasses the proposed similarity argument.
