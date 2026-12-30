# Can equality force a lattice?

08:17 UTC. At degree two the difference in the trace inequality is
one third of
$$
 \sum_{j=1}^n \|[P,[P,X_j]]\|_2^2.
$$
This has a direct geometric interpretation. For every pair $x,y$ of
possible endpoints of two steps, including a return to $x=y$,
the weighted common neighbors with weights $p_{xz}p_{zy}$ must
have centroid $(x+y)/2$ for the difference to vanish everywhere.

I think this forces each connected component to be a full additive
lattice in its own span. The claim should require neither periodicity
nor the common length of the steps, just real symmetric bounded
finite-range weights. Write $P(t)_{xy}=e^{it u\cdot(x-y)}P_{xy}$.
The condition says $[P(t),P'(t)]=0$ for every $t$. Inductively
$[P,P^{(k)}]=0$ at every order, since after differentiation
$[P,P^{(k+1)}]=-[P',P^{(k)}]$ already commutes with $P$.
An operator of the form $[P,T]$ commuting with bounded self-adjoint
$P$ must vanish by boundedness of conjugation by $e^{itP}$.
Analyticity gives pairwise commutativity in all spatial frequencies.

Consequently the weighted shifts of all individual displacements
commute, including each one with its adjoint. The square of its
weight is a diagonal operator commuting with the whole graph. Thus
each displacement that occurs at one vertex occurs with the same
positive weight at every vertex, giving additive closure. Try for
a finite-radius quantitative rigidity statement. The higher-degree
inequality is zero for lattices. It cannot be imposed on arbitrary
optimal packings without treating the nonlattices.
