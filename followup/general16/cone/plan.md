# A projected bound for nearly opposite neighbors

## Objective at 21:42 UTC on December 27

Push the cutoff in the [partners paper](../../solo16/annulus/partners/partners.pdf) below 11.86. At a fixed center let $S$ consist of its contact steps $v$ of length two. Distinct members currently have products in $[-4,-c]\cup\{-1,0,1,2\}$ with $c=1.93$. A smaller $c$ means a weaker hypothesis. The associated squared-distance cutoff is $8+2c$. The existing univariate inequality spends eight units of $\sum(t^2-8)_+$ at each fixed $v$, where $t=-v\cdot w$ for the other steps. A numerical extremum using only this inequality can mix ten partners at $t=\sqrt8$ with two partners near $3.4$. The geometry of these partners is missing from this estimate.

## New inequality

Use $U$ for the number of unpaired contacts, those without their negatives. For a fixed unpaired $v$ take other unpaired $w$ with $t=-v\cdot w$ in a cap of interest, for example $c\le t\le X$ where $X$ bounds all the nonopposite parameters. Write $w'=w+tv/4$, $q(t)=4-t^2/4$. For two such steps the projected product is $a=w_1\cdot w_2-t_1t_2/4$. For a positive scale $b$ use the kernels
\[
 P_0=1,\quad P_1=a/b,\quad
 P_{j+1}=\frac{(2j+13)P_1P_j-jq(t_1)q(t_2)P_{j-1}/b^2}{j+13}.
\]
These are positive semidefinite by the addition theorem in dimension 15, with the factors $(|w'_1||w'_2|/b)^j$ included. Take a vector $f(t)$ supported on the cap, and matrices $B_j\succeq0$. The kernel $K=\sum f(t_1)^TB_j f(t_2)P_j$ can be augmented at degree zero by a row and column for the distinguished point, so that
\[
 \begin{pmatrix}m&d^T\\d&B_0\end{pmatrix}\succeq0.
\]
If $K$ on distinct pairs is nonpositive then
\[
       \sum_{w\ne v}\left(-2d^Tf(t)-K(w,w)\right)\le m .
\]
One can instead check the cyclic sum over the three choices of $v$ in each triple of unpaired contacts, provided the estimate is summed over those $v$. No contact being evaluated may be omitted in a negative term.

With $Z_j$ normalized Gegenbauer polynomials in dimension 16, if
\[
 p(t)+\sum_{j=1}^D\lambda_j Z_j(-t/4)-\lambda_0
          +2d^T f(t)+K(w,w)\le0
\]
for each allowed distinct pair and all $\lambda_j\ge0$, summing gives
\[
      \sum' p(-v\cdot w)
         \le U\left(m+\sum_{j>0}\lambda_j+\lambda_0(U-1)\right).
\]
Here the prime denotes ordered distinct unpaired contacts. Choose $p$ from the charges in the partners paper. Nonnegative multiples of $D_*,D_e,D$ can be included to use their known lower bounds, particularly the cost of a marked pair for $D_*$.

## Early diagnostics

An initial search at $c=1.88$, largest parameter $3.34$, $4175$ contacts all unpaired and projected degrees through five appeared to give a margin of 2.58 per unpaired contact. It sampled all pairs from a fixed grid of heights. It failed on an independent grid respecting the ellipse of feasible heights. The cyclic expression divided by three exceeded $0.001$ near the negatives of pair products $(1,1.92746,2.91182)$. The fitted matrices even had small negative eigenvalues. The numerical objective was unreliable. A change to sampling boundary pairs and solving the triangular expressions directly finds much smaller gains. A proof will need exact matrix tests and polynomial checks on continuous domains. No improved cutoff follows from this file.
