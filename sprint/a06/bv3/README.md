# Average neighbor certificates in dimensions 17–23 and 25–48

These are strict upper bounds on occupied volume fraction for **arbitrary** congruent ball packings. They combine the [a09 average BV3 argument](../../a09/strong/README.md) with high-degree Gram matrices and refitted harmonic coefficients. They use the [a09 packing proof](../../a09/README.md) unchanged.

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

Run from the root with a C11 compiler, the pinned external checkout and python-flint. Optional dimension arguments select a subset.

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
