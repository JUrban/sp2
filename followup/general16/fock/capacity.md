# A dimension-free improvement

07:33 UTC. Replace the critical-grid lower estimate by a determinant capacity argument. Write $k_y$ for the unit coherent vectors, $g_i$ the Gaussian laws of the displaced centers and $A_i=\int k_y k_y^*\,dg_i(y)$. The expected determinant is exactly the squarefree coefficient of
\[
             P(t)=\det(I+\sum t_i A_i).
\]
The usual stable polynomial proof of Gurvits gives the lower bound $e^{-N}\inf_{t>0}P(t)/\prod t_i$. Prove it directly by finite compression and taking derivatives successively, with the factor $e^{-1}$ at each step from concavity of the log in one variable. For infinite rank the coefficient inequalities pass by local uniform convergence at each derivative. Avoid interchanging the infimum and the limit.

Now take any probability measures $\nu_i$ of total density at most $a^d$. At a fixed proportion of the $t_i$, minimize the capacity expression over common scale. This is interior by infinite rank. For $C=(I+\sum t_i A_i)^{-1}$ it gives $\sum s_i=N$ with $s_i=t_i\operatorname{tr}(CA_i)$. Thus
\[
 \log P-\sum_i\log t_i\ \ge\
 -\operatorname{tr}\log C+\sum_i\log \operatorname{tr}(CA_i).
\]
Use the change of law from $g_i$ to $\nu_i$ inside each trace, Jensen and $\log\langle Ck_y,k_y\rangle\ge\langle(\log C)k_y,k_y\rangle$. Integration against $\sum_i\nu_i$ costs at most $-\operatorname{tr}\log C$ by the density constraint and coherent resolution of the identity. It follows that
\[
       -\log Z\le N+\sum_i {\rm KL}(\nu_i\mid g_i).
\]
Use an admissible transport plan convolved with the same Gaussian, and convexity of relative entropy. This gives
\[
       -\log Z\le N+\pi a W/\tau.
\]
At the sixteen-dimensional critical scale the uniform finite test is now $Z\ge\exp(-(1+2\sqrt2\pi/\tau)N)$. The constant in front of $W$ has no slack from the dimension. Next try to detect the loss in the lower comparison and determine whether the unit constant per site is necessary.

For background see [Gurvits on mixed discriminants](https://arxiv.org/abs/math/0406420).
