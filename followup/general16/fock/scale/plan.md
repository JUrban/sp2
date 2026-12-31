# Can the scale derivative detect the density excess?

December 31, 00:43 UTC. The [bounded movement theorem](../fock.pdf)
gives a log determinant criterion. A possible improvement is to focus on
the derivative at just the critical scale, avoiding integration over
scales or computing the determinant itself. Let $z_i$ be the points
in coherent coordinates, including the factor $\sqrt{\pi a}$.
Factor their unit Gram matrix as $G=R^*R$ with $R$ upper triangular.
Compress the $k$th annihilation operator to the coherent span, getting
$T_k=R\,\mathrm{diag}(z_{ik})\,R^{-1}$. These matrices commute.

* **Direct criterion.** The sum $E$ of squared strict upper triangles
  is the scale derivative. It is at least the minimum total monomial
  degree minus $\sum |z_i|^2$. The reverse estimate in the packing
  criterion follows from convexity of the unnormalized log determinant
  in log scale and the bounded movement theorem. Can we control $E$
  directly? The cost of the last column is the mean excitation number
  relative to its site, on the normalized residual of projecting that
  coherent vector off the earlier ones.
* **Curvature.** Rank-one increases in the Hermitian metric make
  the normalized log determinant concave, with an exact squared
  commutator formula. This uses only matrix algebra. For the common
  scale the negative second derivative at scale one is
  $Q=\operatorname{tr}X(X-Y)$, where $X=\sum T_k^*T_k$ and
  $Y=\sum T_kT_k^*$. We can ask whether
  $(d+1)Q\ge\|X-Y\|_F^2$. This works for homogeneous subspaces
  invariant by lowering, fails for general commuting matrices,
  and is unsettled on the span of coherent vectors. Gradient searches
  so far are consistent with the conjecture up to ill conditioning.
  Even concavity by itself would need a further geometric estimate.
* **Use separation.** A pure analytic bound for $E$ on arbitrary
  coherent spans cannot suffice. One option is to exploit freedom
  of orthogonal complex structure. The real Gaussian Gram matrix
  stays well conditioned for any fixed positive scale on separated
  arrays, whereas the coherent matrix is sensitive to the dimension.
  Another is to study the conditional excitation costs for an array
  growing from an exposed boundary. Aim for $o(NR^2)$ in balls of
  radius $R$, with small independent movements allowed.

The first objective is an elementary, checkable derivative criterion
including its exact supercritical asymptotic. The open part remains
the required upper estimate from separation alone.
