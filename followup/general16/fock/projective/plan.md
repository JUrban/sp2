# Can the projection be compared to the unweighted Gram matrix?

December 31, 01:22 UTC. In the [projection theorem](../projection/README.md)
one can take all the column-sampling weights equal. The diagonal
then has mean $p$, not necessarily constant. The same moment and
Gaussian comparisons still hold. Try adding an extra signed radial
measure from the mixed product $B_{ij}\overline{G_{ij}}$
with $G$ the physical coherent Gram matrix, after correcting phases.

Write $\gamma$ for true pair masses per site including the diagonal,
$\nu$ for the squared projection probabilities, and $\eta$ for a
signed measure with the Gaussian factor split out. Seek the conditions
$$
 \nu(0)\ge p,\quad \eta(0)=p,\qquad
 |d\eta|^2\le p\,d\gamma\,d\nu .
$$
For each $n\ge0$ the Gaussian times the normalized associated Laguerre
polynomial of order $n$ gives an expectation between zero and one
against $\eta$, by changing the window in the coherent Gram matrix.
The expectation for $n=0$ must be exactly one by inclusion of the
coherent span. Test the necessary conditions numerically on the
three-point obstruction and on the approximate unrestricted dual.
Only pursue a full derivation if there is appreciable effect, or
if the sign test leads to an independently useful exact identity.

The approximate dual needs the long-edge multiplier in addition to
the short counts. Its ordinary scaled Gaussian sum should be at least
one at every scale. It falls to 0.99995 at small scales from the
finite fit and margins, so compare to controls with an allowed error.
