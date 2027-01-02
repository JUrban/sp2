# Sharp interaction bounds for arbitrary masses

[18-page proof](price.pdf) · [LaTeX](price.tex) · [Original plan](plan.md) · [Spatial cutoff](amendment.md) · [Constant term and global estimates](../README.md)

There is an **unconditional sharp family of energy inequalities** for free masses in dimension sixteen. All positions, periods, and weights may vary. We can even include diffuse mass. This is a draft with a new analytic argument. It needs independent review.

Normalize the [banded modular pair](../../../../../../solo16/modular.pdf) to $M(0)=1$ and $\int M=16$. Put $U(x)=\widehat M(x/\sqrt2)/16$, take the [signed cardinal kernel](../../../cardinal.pdf) $C$, and write $c=45/128$. For a nonnegative periodic measure $\mu$ of mass $m$ in volume $V$ put $B=\sum b_x^2$ for the atoms per cell. Write $H[\mu]$ for the ordered pair sum, or integral, of $H$ with one end per cell and the other in the whole space.

For any $\alpha>0$ and all sufficiently large **finite** $t$ one has
$$
   K[\mu]-\alpha B\ge 16(c+t)m^2/V,\qquad
   K=C-(1-c-\alpha)U+t M .
$$
Equality at nonzero mass occurs exactly on multiples of the periodic optima with even squared distances, including Barnes–Wall and the nonlattices. The smooth part of the kernel has a Fourier transform changing sign infinitely often. This is a statement about nonnegative measures.

### What the proof uses

1. **Two simultaneous errors.** Put $\delta=\mu-dx/16$, $F=(C-(1-c)U)[\delta]$, $S=U[\mu]-B\ge0$, $Q=M[\delta]\ge0$. For every $\epsilon>0$ we prove $|F|\le\epsilon S+T_\epsilon Q$ with $T_\epsilon=O(\epsilon^{-18})$ as $\epsilon$ tends to zero. A diffuse cosine gives the lower rate $\Omega(1/\epsilon)$. At the normalized mass $m=V/16$, the difference in the displayed bound is $F+\alpha S+tQ$.
2. **Observing between the sites.** A first-order invisibility condition on a displaced reference gives a periodic system with a positive spring for every pair. Its symbol is invertible off the origin. Simple zeros on the reciprocal shells then leave only infinitesimal isometries. This gives linear control of matching errors on balls, improving the square-root cost from observing at the sites only.
3. **Moving the first variation.** The contact pressure cancels the diagonal coefficient $45/128$. A linear row on the reference whose sum vanishes on affine and periodic changes is the divergence of rows killing all rigid motions. The arrows have bounded length. The data used to evaluate a row reach arbitrarily far with rapidly decreasing coefficients. This gives a quadratic remainder in the presence of slowly varying orientation.
4. **Light and diffuse mass.** The light part must be removed from both factors. Commuting a slow spatial cutoff through the kernel controls the error. A volume bound on spatial neighborhoods yields polynomial dependence on $\epsilon$.
5. **At separation two**, even with arbitrary positive weights, $S+|F|\ll Q$ and the mean squared mismatch from a reference on any fixed ball is controlled by the same budget. All real $\alpha$ now work. For unit masses this is related to [comparisons from four-point data](../../../../../uniqueness/lines/shear/arc/quant/spectral/README.md).

### What is still missing

The [binary construction](../free/scans/README.md) disproves the stronger free energy conjecture, the case $\alpha=1-c,\ t=0$. On a packing, $C$ is nonpositive at every off-diagonal distance, whereas $tM$ is positive on some distance bands for any $t>0$. This proof supplies no small explicit value for $t$ and no new upper bound on ordinary sphere packings. The general theorem remains open. See also the [nonlinear reformulation](../level/README.md) and [variational conditions](../free/README.md).

**[A necessary transition if positive cost is needed](critical/README.md)** uses the [varying-orientation bound](turn/README.md). Every bounded number of changed sites on any reference would miss the critical value by a strict margin. At that value some different ground state would have the same mass density as Barnes–Wall.
