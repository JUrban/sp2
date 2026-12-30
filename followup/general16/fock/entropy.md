# An entropy formula for the packing density

07:34 UTC. A stronger estimate and a possible two-sided formula, valid in every complex dimension. Put $m=a^d\,dy$ and $H(s)=s+(1-s)\log(1-s)$ on $[0,1]$. For any probability laws $\nu_i$ of total density $v\le1$ relative to $m$ the capacity proof can retain
\[
 -\log Z\le \int H(v)\,dm+\sum_i{\rm KL}(\nu_i\mid g_i).
\]
Indeed use the notation of [the capacity argument](capacity.md) with arbitrary positive $t_i$. Write $u(y)=\langle Ck_y,k_y\rangle$. Jensen gives $\log P\ge-\int\log u\,dm$. Also $\sum_i-\log s_i\ge N-\operatorname{tr}(I-C)=N-\int(1-u)\,dm$. Change Gaussian laws to $\nu_i$ in the remaining logarithms. The pointwise minimum in $u$ occurs at $u=1-v$, yielding the estimate. No common-scale optimization is needed.

Let $\rho$ be the supremal number density of two-separated sets, $r=\rho/a^d$ and $F_\tau$ the supremum of $(-\log Z)/N$ over all finite such sets. When $r\le1$ there is an assignment to disjoint regions inside the radius-two balls, each of volume $1/\rho$. For any finite set the union volume is at least $N/\rho$ by averaging small replacements against periodic sets approaching $\rho$, which suffices by Hall. Convolve these assignments with the same displacement Gaussian. Then $v\le r$, so
\[
              F_\tau\le H(r)/r+4\pi a/\tau .
\]
When $r>1$ the previous argument gives infinity at every scale.

For the other direction take balls approaching the optimal density. Group centers in cubes of side $\ell$ and dominate each Gaussian by one centered at the box center, slightly broader. For each of the $K$ nonempty boxes, with $n_j$ centers and corresponding state $A_j$, the modified determinant is the coefficient of $\prod t_j^{n_j}$ in $\det(I+\sum t_j A_j)$ times $\prod n_j!$. Set $t_j=t n_j$. Bound the logarithm of the determinant **above** by Jensen on the coherent vectors. At each fixed jitter width, all but $o(N)$ of the mass in the symbol stays in the original ball with a small buffer. Thus in the large-ball limit for any $t>0$
\[
       F_\tau\ge1+\log t-r^{-1}\log(1+tr)-o_\tau(1)
\]
where the error comes from broadening the Gaussian and Stirling's formula on $K=O(N/\ell^{2d})$ boxes. Take $\ell=\tau^{1/4}$, first let the ball grow at each fixed $\tau$, then send $\tau$ to infinity. The maximum over $t$ gives $H(r)/r$, including one at criticality.

This is an exact density formula for a different problem of bounding a positive determinant from below. No numerical improvement to the packing bound yet. Try to make it useful by deriving sufficient local or analytic criteria on the operators. Also explore the same formula for independent random points or a broader class of reproducing kernels.
