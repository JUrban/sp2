# Average neighbor certificates in dimensions 17–23 and 25–48

These are strict upper bounds on occupied volume fraction for **arbitrary** congruent ball packings. They combine the [a09 average BV3 argument](../../a09/strong/README.md) with high-degree Gram matrices and refitted harmonic coefficients. They use the [a09 packing proof](../../a09/README.md) with the degree allowances below. The [joined table](results.csv) gives each strict upper bound, the a09 comparison value, the relative decrease in parts per million and the SHA-256 digest of the local witness.

## Results

The [full replay](replay.log) verifies 86 degree bounds across 31 witnesses. All improve the corresponding [a09 bounds](../../a09/results.csv), with median relative decrease about 297 parts per million. For dimensions 25–48 the decreases range from 86.6 to 654 parts per million. For the seven dimensions with power-weighted records the numerical results are

| Dimension | Strict upper bound | Relative decrease in ppm |
|---:|---:|---:|
| 17 | 0.017543005503117 | 18186.32 |
| 18 | 0.012713389942494 | 7018.93 |
| 19 | 0.0090957727584408 | 295.40 |
| 20 | 0.0065296679566665 | 228.80 |
| 21 | 0.0047729960518464 | 406.25 |
| 22 | 0.0035462447082691 | 638.34 |
| 23 | 0.0025753134150165 | 194.64 |

These are comparisons against the a09 files in this repository. No claim about priority is needed for any of the inequalities.

## Average degree

Normalize the minimum separation to one, and use the graph of pairs at squared distance strictly below $T=1/(2(1-c))$. In the notation of the a09 average argument, take the base matrices $G_k,B$ and **multiply them all by one positive rational** $\lambda$. Replace the nonnegative harmonic coefficients by the independent rational vector $a$ of length $2D$. If $F_0,S_0$ denote the base polynomials formed from the unscaled $G_k$, the new pair polynomial and degree objective are
$$
 p(x)=1+\lambda(2b_{01}+b_{11}+S_0(x,x,1))
           +\sum_{j=1}^{2D}a_jP_j^n(x),\qquad
 N=1+\lambda(b_{00}+F_0(1,1,1))+\sum_{j=1}^{2D}a_j.
$$
The three-variable condition $3b_{11}+S_0(u,v,t)\le0$ is homogeneous in the matrices. Thus the original exact matrix and triple checks suffice at the original cutoff. The coefficients $a_j$ only enter the pair condition and objective. The proof checks their signs and the two displayed expressions separately.

For a vertex of degree $M$, the ordered pair sum of $p$ over distinct neighbors is at least $M(M-N)$ by the BV3 calculation. Nonadjacent neighbors have cosine at most $1/2$. We check $p<0$ on $[-1,1/2]$. Adjacent neighbors complete a triangle. As in a09, summing over vertices groups their contributions by triangle. For each triangle one can divide its squared sides by the smallest, giving $1,A,B'$ with $1\le A,B'\le T\le21/20$. We prove separate convexity of the sum of $p$ at its three cosines by checking
$$
 p''>0,\qquad p''>4p'\qquad(1-T/2\le x\le c).
$$
Indeed, one cosine is affine in $A$, and the other two satisfy $x''<0$ and $0<-x''/(x')^2<4$ by [the a09 derivative estimate](../../a09/strong/README.md). Thus even where $p'<0$, the second derivative of $p(x(A))$ is positive. The same holds for $B'$. It remains to check $3p(1/2)$ and the two other corner sums
$$
 p(1-T/2)+2p(\sqrt T/2),\qquad p(c)+2p(1/(2\sqrt T)).
$$
All are strictly negative. Summing and applying Cauchy–Schwarz gives average degree at most $N$. The averaging works over periodic cells after enlarging the periods as in a09. Each nonnegative cost $C_i$ in the packing inequalities buys the allowance $C_i/\widehat N_i$ for squared distances below $T_i$, where $\widehat N_i$ rounds $N_i$ up to a multiple of $10^{-6}$.

## Proof files

Each witness contains a list of cap records. A **source** record identifies a base file from [the pinned release](../../../external/alexlegeartis_SpherePackings/research/contact_layers_20261225/) or [the workspace](../../../bounds/caps/), selected by the dimension and checked by hash. A **base** record embeds a new dyadic matrix witness. In either case the **scale** and **harmonics** fields give $\lambda$ and $a$. The [verifier](strong_verifier.py) checks the base blocks by the pinned C11 verifier of Kremer and Calistra Labs. The auxiliary $b_{00},b_{01}$ used in the C input are absent from the $G_k$ and the triple condition. The [pair verifier](certificate.py) verifies the original $B$ exactly, uses rational Bernstein subdivision for the signs and Arb balls for the square roots. The proof then calls the same angular and radial routines used in a09. All numerical search is separate from replay.

Run from the root with a C11 compiler, the pinned external checkout and python-flint. Optional dimension arguments select a subset. With no arguments the verifier also checks the table entries and witness digests. Assertions must be enabled.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 taskset -c 16 venv/bin/python sprint/a06/bv3/strong_verifier.py
~~~

## Discovery

The [refit](reweight.py) uses the [a09 Chebyshev model](../../a09/strong/shrink.py) and adds constraints at numerical roots of the derivative of the current pair polynomial. This catches narrow maxima close to the left endpoint. The [radial LP](fit.py) refits the charge costs, amplitude and radial coefficients. To reproduce a search from existing high-degree matrices, run the following from the root using a single-threaded numerical environment.

~~~sh
cd sprint/a06/bv3
../../../venv/bin/python -c "from strong_verifier import compile_checker,HERE; compile_checker(HERE/'bv3')"
../../../venv/bin/python reweight.py 17
~~~

For additional cutoffs, [transport.py](transport.py) imports the [SpherePackings factor projection](../../../external/alexlegeartis_SpherePackings/research/nested_counts_37_20261225/discovery/example.py) with the pinned [Calistra starting matrices](../../../external/calistra-labs_calistra-math-proofs/kissing-upper-bounds/). It substitutes the two cyclic corner averages and their Jacobians, keeps a coarse grid of pair conditions alongside the most active constraints, and searches for further three-point violations. For wider cutoffs, [wide.py](wide.py) and [exchange.py](exchange.py) use the shifted Chebyshev model and factor corrections of [a09](../../a09/strong/). They also add candidate points from the same SpherePackings scanner. The local [scan.cpp](scan.cpp) is copied from a09 for the numerical search. The scanner is only a way to locate new constraints. Acceptance always requires the unmodified C11 checker and full continuous sign checks.

Example search commands in this directory, after compilation above, using NumPy, SciPy, mpmath, CVXOPT and HiGHS for discovery, are

~~~sh
../../../venv/bin/python transport.py 17 .50055 .007 work/narrow --tm 1.5e-8
../../../venv/bin/python transport.py 17 .50125 .014 work/middle --tm 3e-8
../../../venv/bin/python wide.py 17 .505 work/wide --tm 5e-8
../../../venv/bin/python fit.py 17 work/narrow.proof.json work/middle.proof.json work/wide.proof.json
~~~

These are numerical searches. Different starts and roundoff can change convergence. Each stored witness is sufficient for replay.

## Power-weighted allowances

A witness with a **powers** field instead uses [the weighted BV3 proof from a19](../../a19/bv3/README.md). Independently retain incident neighbors with probability $a^{-k}$ at squared distance $a$ below the cutoff. The expected ordered pair sum then uses products of the two weights. In a triangle of squared sides $a,b,d$, cyclic summation gives the common positive factor $2(abd)^{-k}$ times
$$
 a^k p(x_a)+b^k p(x_b)+d^k p(x_d),
$$
where $x_a$ is the cosine opposite the side of squared length $a$. The [weighted pair verifier](../../a19/bv3/weighted.py) checks this sum is nonpositive using the [integer triangle test](../../a19/bv3/triangle.py) for small positive powers or the derivative criterion in the same proof for larger powers. Jensen's inequality for the square of the retained degree and Cauchy–Schwarz bound the average weighted degree by $N$. The radial allowance at $a<T_i$ for cost $C_i$ becomes $C_i a^{-k_i}/\widehat N_i$. The corresponding radial checker is also imported from a19. These records embed the scaled matrices and coefficients directly.

For the auxiliary C input, the checker uses $b_{00}=2^{58}$ and a negative $b_{01}$ chosen according to $b_{11}$. This only facilitates the unrelated one-dimensional test, and the original $B$ is checked independently. The [a19 search](../../a19/bv3/search_weighted.sh) can also be used from a separate copy of the a19 directory at the same depth in the tree. Some numerical starts use extra separating points as in [exchange.py](exchange.py).

For some dimensions, minimizing the pair objective before using the three-point slack gives a zero scale on the Gram matrices. [force_weight.py](force_weight.py) instead retains the full matrix fit and applies the two-by-two optimization from [weighted_fit.py](../../a19/bv3/weighted_fit.py) directly. Write $N_0$ for the sum of the harmonic coefficients and $F(1,1,1)$ before scaling. With $t>0$ chosen from the available triple slack, multiply all $G_k$ and all harmonic coefficients by $\alpha>0$, set $b_{11}=\alpha t$, and set $b_{01}=(\alpha-1-\alpha t)/2$. The new pair polynomial is $\alpha$ times the original polynomial with $B=0$. Minimizing $1+\alpha N_0+b_{01}^2/b_{11}$ gives
$$
 \alpha=((1-t)^2+4tN_0)^{-1/2}.
$$
The optimizer rounds the parameters to dyadics, adds a positive guard to $b_{00}$, and tests the resulting witness directly. For a polished weighted file from the a19 discovery process, a search can be run with

~~~sh
../../../venv/bin/python force_weight.py 18 work/s18_.55_12_p.json .55 --margin 5e-6
~~~

The optional argument **--adjusted** also refits the harmonic coefficients. This applies a suggestion of a05. Suppose the Gram matrices have scale $z_0\ge0$ before the common scaling above and take $t=r z_0$. With $N_0$ the linear objective of the harmonic fit and $x$ the optimized bound minus one, we have
$$
 N_0=x+r z_0 x(x-1).
$$
For a proposed objective $x$, decrease the cost of the Gram column by $r x(x-1)$ and solve the pair LP again. Iterate on $x$ using the resulting objective and Gram scale. Each candidate ultimately uses the same direct verification. The adjustment gave the first power-weighted records for dimensions 17 and 18 a further improvement with **--frac .978 --adjusted**.

[combine.py](combine.py) accepts ordinary and weighted proof files for one dimension and reoptimizes the radial LP with those allowances together. Ordinary records then have power zero. For example, the dimension 17 witness uses three ordinary cutoffs and two positive-power cutoffs. The **--free** option in [transport.py](transport.py) follows an extension from [a05](../../a05/bv3/blend.py) and postpones the triangle constraints to the power refit. The dimension 20–23 power-weighted records come from that search by a05. Dimension 19 uses the same approach with additional stationary-point constraints in [reweight.py](reweight.py). Even with this option the final power checks remain mandatory.

## Mixed allowances with variance

For **correction** enabled, the positive powers use the [a19 variance and shifted-root argument](../../a19/bv3/README.md), with tangent parameter one. At a center write $W=\sum_i q_i$ and $V=\sum_i q_i(1-q_i)$, where $q_i=a_i^{-k}$ inside the cutoff. Let $A$ be the sum of harmonic coefficients, $B_0=F(1,1,1)$, $\lambda$ the rational **self_shift** between zero and one and
$$
 f(x)=F(x,x,1)+2\lambda F(1,x,x),\qquad
 g=1+A+(2\lambda-\lambda^2)B_0.
$$
The strengthened pair sum with bracket
$$
 p(x_{ij})-\left(1-\frac{q_i+q_j}{2}\right)f(x_{ij})
$$
and weight $q_iq_j$ has lower bound $W^2-NW+gV$. We check $f>0$ throughout $[-1,c]$. If **discard_diagonal** is true, the original triangle test on $p$ alone suffices since the correction to the bracket is nonpositive. Otherwise we use the a19 corrected triangle test. In both cases the sum over centers is nonpositive. With the rounded upper bound $\widehat N\ge N$, the inequality $W^2\ge 2\widehat N W-\widehat N^2$ yields
$$
 \operatorname{avg}\left(W+\frac{g}{\widehat N} V\right)\le\widehat N.
$$
Thus the radial allowance uses $q+(g/\widehat N)q(1-q)$ in place of $q$. For power zero there is no variance and we keep the ordinary proof, taking the multiplier of $V$ to be zero. The [variance refit](variance_fit.py) accepts a mixed file and tests improvements. As with all other search programs, its output requires a fresh proof replay.

~~~sh
../../../venv/bin/python variance_fit.py 17 131/500 --corrected 9 11
../../../venv/bin/python variance_fit.py 18 67/250 --corrected 12
~~~

For the dimension 19 search, [power_cap.py](power_cap.py) converts a transported raw Gram record to a fresh weighted record with the specified integer power using the stationary-point LP. For example, with the original dimension 19 ordinary-only certificate in place, the following commands search for the third cutoff and refit the radial polynomial. The search used a warm start from an earlier transport at a narrower cutoff, which can affect convergence. The final embedded matrices suffice for exact replay.

~~~sh
../../../venv/bin/python transport.py 19 .5025 .021 work/free19 --tm 1.5e-8 --free
../../../venv/bin/python power_cap.py work/free19.json work/free19.cap.json 1
../../../venv/bin/python variance_fit.py 19 1/10 --extra 1 work/free19.cap.json
~~~

Dimensions 20–23 start with the mixed files from [a05](../../a05/bv3/README.md). The full shifted triangle test permits power one at the narrowest cutoff in each of these dimensions. The commands below apply the correction to the respective a05 files after copying them into this directory's **certificates** subdirectory.

~~~sh
../../../venv/bin/python variance_fit.py 20 12/125 --corrected 1 1
../../../venv/bin/python variance_fit.py 21 9/50 --corrected 1 1
../../../venv/bin/python variance_fit.py 22 89/500 --corrected 1 1
../../../venv/bin/python variance_fit.py 23 203/1000 --corrected 1 1 1
~~~
