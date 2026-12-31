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
## Use several scales together

01:24 UTC. For the unbalanced projections the entrywise product
of $B_s$ with the coherent Gram matrix $G_{t-s}$ has range
contained in the range of $B_t$ for $0<s<t$. Indeed, multiplying
sampled Fock functions of scales $s,t-s$ gives a sampled Fock
function of scale $t$. Alternatively use closed spans under
entrywise products of Gram columns.

Hence the product of the first operator with $B_t$ is unchanged.
For each squared distance retain the real Gram matrix of
$B_s(x,y)/\sqrt{p_s}$ with the coherent phase removed, in all the
chosen scales and also the constant one. Average over pairs per site.
The pair entries summed with the Gaussian of the scale **difference**
must equal $\sqrt{p_s/p_t}$, where $p_s=s^d/\delta$. For the
constant one against scale $t$ the corresponding sum is
$1/\sqrt{p_t}$. Higher Laguerre expectations are between zero
and these targets by the positive contraction inequalities.

The first single-scale tests give close to no effect on any of
the obstruction models. Try enforcing simultaneous positive
semidefiniteness at different scales and test integrated
constraints against the numerical fake including all seven shells.
