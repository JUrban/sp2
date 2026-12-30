# Finite information per unit volume, even at arbitrarily fine accuracy

08:03 UTC. Let $s$ be the number of interior coordinates, $q$ the
number of boundary coordinates. Take $s$ quadratic equations $F(u,v)=0$
whose derivative in the $s$ interior variables $u$ is invertible.
We need the closure of such real solutions. There are elementary
estimates in both algebra and metric entropy.

1. For a common polynomial on any $q+1$ coordinates perturb by
   $t u_i^3$ in the $i$th equation. Over the field of rational
   functions of $t$, reduce all $u_i^3$ by the new equations. A
   polynomial of total degree at most $D$ reduces to a combination of
   at most $3^s\binom{D+q}q$ monomials. More monomials occur on $q+1$
   variables once $D=(q+1)3^s$. Clear denominators in the dependence
   and cancel the common power of $t$. At $t=0$ at least one coefficient
   survives. Every nonsingular real solution persists with $v$ fixed,
   so the specialization applies on the closure.
2. For the metric entropy, perturb instead to $F=z$ for generic small
   $z$. Every finite sample of nonsingular solutions persists. In a
   coordinate grid of mesh $\epsilon$ we can avoid *all* affine faces
   of codimension above $q$, since their images under $F$ are null.
   For every closed mesh cube hit by the perturbed variety select a
   face of greatest codimension hit. It has no zero on the boundary of
   that face. On a given coordinate plane each such open face then
   supplies a distinct critical point of
   $|F-z|^2+\delta\sum x_i^6$ in the free coordinates, for small common
   $\delta>0$. There are at most $5^m$ such points in $m$ free dimensions
   by reduction using the leading pure fifth powers in the gradient.
   Each face belongs to at most $2^q$ cubes and the number of relevant
   coordinate planes in a product of unit intervals is at most
   $2^{s+q}(C/\epsilon)^q$. This bounds the packing number in the closure,
   with no negative power of $\epsilon$ for the interior.

Marking coarse unit locations with bounded occupancy identifies the
possible contact lists at a cost exponential in volume. Hence we should
obtain an optimal infinite packing whose patches in cubes of side $R$
have covering number at most
$$
      \exp(C_n R^n)(C_n/\epsilon)^{C_n R^{n-1}} .
$$
No small denominator or uniform conditioning is required. This gives
finite topological entropy in the translation orbit closure. The
approach uses a pure-power perturbation in place of a general bound on
the number of components of a real variety.
