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
