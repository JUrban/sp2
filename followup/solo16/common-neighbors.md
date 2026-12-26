# Using the distant edge of an incomplete triangle

The minimum distance is one. All scalar distances below, except actual side lengths in the triangle test, are **squared** distances. For unrestricted packing in dimension 16, [mid.json](mid.json) proves the upper bound
\[
  \Delta_{16} < 0.022840619899835.
\]
The starting [certificate](../d16/refined.json) gave 0.022860998147921. Both refer to occupied volume fraction. Neither implies optimality of the Barnes–Wall construction.

## What changes

An angular moment estimate counts pairs of neighbors around each center. A triangle with three short edges permits cancellations among its three angles. A triangle with two short edges has a single contributing angle. We permit that angle to contribute a small positive amount, and bound the sum of those amounts by fixing the two endpoints of the long edge. All contributing centers lie in a small ball about its midpoint. The negative part of the Fourier test function at that distance pays for all those centers together.

We give the precise finite inequalities, including how to use overlapping intervals without double spending. The same proof works with any finite collection of caps satisfying the conditions below.

## Local inequality

Use the notation and proof of the [three-point moment inequality](../../sprint/a09/strong/README.md) and its [shifted diagonal correction](../../sprint/a19/bv3/README.md). For one cap choose \(1<T<2\), \(c=1-1/(2T)\) and integer \(k>0\). At a center, keep directions to sites with squared distance \(a<T\), using weight \(q(a)=a^{-k}\). Between any two such directions the cosine \(x=(a+b-d)/(2\sqrt{ab})\) is at most \(c\), by \(d\ge1\) and monotonicity in the adjacent squared lengths. If \(d\ge T\), it is at most \(1/2\).

Let \(F\) be the projected positive semidefinite kernel specified in the three-point proof, \(S\) its sum over the three choices of projection, \(B=(b_{ij})_{0\le i,j\le1}\succeq0\). Require \(S+3b_{11}\le0\) on the feasible triples of distinct directions, with all three cosines at most \(c\). Each record in the file scales both the old kernel and the old matrix by the same positive factor. This preserves that sign and positive semidefiniteness. Use any new nonnegative harmonic coefficients \(a_j\) of positive degree. Let \(P_j^{16}\) be the dimension-16 Gegenbauer polynomials normalized at one. With \(0\le\lambda\le1\), put
\[
\begin{aligned}
 p(x)&=1+2b_{01}+b_{11}+S(x,x,1)+\sum_j a_jP_j^{16}(x),\\
 f(x)&=F(x,x,1)+2\lambda F(1,x,x),\\
 N&=1+b_{00}+\sum_j a_j+F(1,1,1),\\
 A&=1+\sum_j a_j+(2\lambda-\lambda^2)F(1,1,1).
\end{aligned}
\]
We require \(f\ge0\) throughout \([-1,c]\). Write \(W=\sum q_i,\ V=\sum q_i(1-q_i)\), with \(i\) running over neighbors of the chosen center. The local inequality is
\[
 U=\sum_{i\ne j} q_iq_j\big[p(x_{ij})-(1-(q_i+q_j)/2)f(x_{ij})\big]
 \ \ge\ W^2-NW+AV.
\tag{1}
\]
For clarity, take an independent Bernoulli sample with probabilities \(q_i\). The expected square of its size is \(W^2+V\). Each positive-degree harmonic supplies the off-diagonal lower bound \(-\sum q_i^2=-W+V\) by positivity on the deterministic weights. For each projection \(i\), condition on its inclusion and subtract the nonnegative kernel form with component \(1-\lambda(1-q_i)\) at \(i\) and \(q_j\) elsewhere. The difference has diagonal terms \(q_j(1-q_j)F(x_{ij},x_{ij},1)\) at \(j\ne i\), cross terms \(2\lambda(1-q_i)q_j F(1,x_{ij},x_{ij})\), and a root term at least \((1-q_i)(2\lambda-\lambda^2)F(1,1,1)\). Multiply by \(q_i\), sum and symmetrize. The distinct-triple sign and the two-by-two matrix inequality on the sampled set then give (1).

Summing \(U\) over all centers groups the terms by triangles. For three edges below \(T\), the two orientations give twice the sum of the three corresponding terms in (1). We certify a nonpositive sum for adjacent sides drawn from \(1,u,v\) with \(1\le u\le v\le\sqrt T\), using the exact bivariate Bernstein test in the shifted proof. Indeed, divide a general triangle by its shortest length. This preserves cosines and increases all weights by the same factor. Each bracket increases weakly since \(f\ge0\), so the normalized sign suffices. For fewer than two edges below \(T\) the sum is zero.

## Common centers and a budget per long edge

Fix \(h>0\) and adjacent intervals \([L_j,R_j]\) covering a subinterval of \((\max T,4)\), common to all caps. Let \(b_j\ge0\) be a common table of prices. For \(x\le1/2\) put \(y=2(1-x)\). Require \(p(x)\le0\) outside these intervals and
\[
 p(x)\le b_j,\qquad
 p(x)\le \tfrac12(1-(1+h)^{-k}) f(x)
 \quad\text{whenever }y\in[L_j,R_j].
\tag{2}
\]
These are one-variable polynomial inequalities.

Consider a positive contribution from an incomplete triangle with adjacent squared sides \(a,b\), opposite \(d\ge T\). By (2) and \(f\ge0\), positivity forces
\[
  q(a)q(b)\ \ge\ q(a)+q(b)-1\ >\ (1+h)^{-k}.
\]
Thus \(ab<1+h\) and \(a+b\le1+ab<2+h\). Also
\[
 0\le d-y=(a+b-2)-2x(\sqrt{ab}-1)<2h
\]
by \(2(\sqrt{ab}-1)\le a+b-2\). The contribution is at most \(b_j\) and \(d\in[L_j,R_j+2h]\). Every possible contributing center lies within squared radius
\[
 H(d)=(2+h)/2-d/4
\]
of the midpoint of the two fixed endpoints, by the parallelogram identity.

For \(H_j=H(L_j)<1/4\) use \(K_j=1\). Otherwise \(H_j<1\). A set of two or more centers in this ball cannot contain the midpoint. Project to unit directions from it. The cosine between any two directions is at most \(t=1-1/(2H_j)\), by monotonicity of the cosine for adjacent squared lengths at most \(H_j<1\) and separation at least one. For a polynomial \(D\) nonpositive on \([-1,t]\) with nonnegative Gegenbauer coefficients and positive constant coefficient \(D_0\), summing over ordered pairs including the diagonal gives \(K\le D(1)/D_0\). Take the smallest integer upper bound by rounding down, using these polynomials when the given conditions hold.
\[
 \begin{array}{c|c|c}
 D(x)&D_0&\text{condition}\\ \hline
 x-t&-t&t<0\\
 (x+1)(x-t)&1/16-t&t<1/16\\
 (x+b)^2(x-t),\ b=1/(16t)&(2b-t)/16-tb^2&0<t<1/4
 \end{array}
\]
For the cubic the signs of the other coefficients are those of \(b^2-2bt+3/18,\ 2b-t,\ 1\). All are positive in the indicated range.

**Overlaps.** Fix an *ordered* pair of endpoints at distance squared \(d\). Among all intervals with \(d\in[L_j,R_j+2h]\), choose one with the largest \(b_j\). With no such interval there is nothing positive to charge. Every contributing center, including those from other intervals or caps, lies in the same ball with squared radius \(H(d)\le H_j\). There are at most \(K_j\) such centers. Each center contributes at most \(b_j\) for each cap. Consequently for cap multipliers \(\alpha_i\ge0\) the sum of positive contributions to \(\sum_i\alpha_i U_i\) for these endpoints is at most \(K_j b_j \sum_i\alpha_i\). The reversed ordering is accounted for by the reversed radial pair. No factor of two is needed.

## Deducing the density

For cap \(i\), use \(W^2\ge 2M_iW-M_i^2\) in (1). The total short-edge allowance per ordered pair of squared length \(d\) is
\[
 L(d)=\sum_{i:d<T_i}\alpha_i\big[(2M_i-N_i+A_i)d^{-k_i}-A_i d^{-2k_i}\big].
\]
Its sum per site is bounded on average by \(\sum_i\alpha_i M_i^2\) plus the average of \(\sum_i\alpha_i U_i\). Let \(P\) be a rational combination of the Laguerre polynomials of parameter 7 normalized to value one at zero. Let \(H\) be the same combination with alternating signs. For rational \(s>0\) set \(g(d)=P(sd)e^{-sd/2}\). Check
\[
\begin{aligned}
 H(x)&\ge0\quad(x\ge0),\qquad H(0)>0,\\
 g(d)&\le L(d)\quad(1\le d<\max T_i),\\
 g(d)&\le0\quad(d\ge\max T_i),\\
 g(d)&\le -K_jb_j\sum_i\alpha_i\quad(L_j\le d\le R_j+2h)\quad\text{for each }j .
\end{aligned}
\]
By the preceding bound, the sum of \(g\) over ordered distinct pairs per site is at most \(\sum_i \alpha_i M_i^2\) on average. For a periodic packing all the preceding local sums can be taken per fundamental domain, counting every translate. The radial function \(x\mapsto g(|x|^2)\) is Schwartz with nonnegative Fourier transform and integral \((2\pi/s)^8 H(0)\), by the Gaussian–Laguerre transform. Poisson summation on the period lattice bounds the center density times this integral by the average sum including the diagonal. Multiplication by the ball volume \(\pi^8/(8!\,2^{16})\) gives
\[
 \Delta_{16}\le (s/8)^8\frac{P(0)+\sum_i\alpha_i M_i^2}{8!\,H(0)}.
\]
The same bound holds without periodicity by periodizing large finite boxes with a unit gap. Boundary losses vanish relative to volume, by separation. Equivalently a large ball can be partitioned into such boxes and a boundary region of vanishing relative volume.

## Reproduction

From the repository root, unpack the inputs as described [here](../d16/README.md). Use Python with python-flint and assertions enabled, and C11 and C++20 compilers.

~~~sh
python -B followup/solo16/check_mid.py
python -B followup/solo16/cross_mid.py
~~~

Both programs use the same two input files and mathematical reduction. The [first replay](mid-primary.log) uses the C11 triple checker, exact Bernstein signs, Laguerre coefficients by binomial expansion, convex tangents and secants for exponential powers and Arb enclosures. The [second replay](mid-independent.log) uses the independent integer C++ triple verifier, rational Sturm and Descartes signs, bivariate integer polynomial operations, the compact profile line checker and interval derivatives. Each reconstructs the ball bounds and checks the rational endpoint. These are computational proofs with shared mathematical assumptions.

To search again with SciPy, NumPy and highspy installed, run the following command. Rounding and the LP solver version can change the candidate. Only the replay checks matter.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B followup/solo16/gen_mid.py /tmp/candidate.json
~~~

The search keeps the old radial polynomial, replacing each short charge by one with exactly the same two coefficients. For old parameters marked by a prime, set \(\alpha=\alpha'A'/A\) and \(M=(N+(2M'-N')A/A')/2\). The old values incorporate the original rounding of \(N'\). This can decrease \(\alpha M^2\). An earlier, very small angular allowance is omitted and all radial signs are tested again from scratch.

## Finer table

The same proof with [mid-fine.json](mid-fine.json) gives **0.022835881621590**. It uses 580 intervals, common squared-length tolerance 0.004 and harmonics through degree 40. The provisional prices were reduced by 0.000003, floored at zero, after a coarse grid missed a minimum near squared length 1.7453. The [first](mid-fine-primary.log) and [second](mid-fine-independent.log) checks both cover continuous intervals.

~~~sh
cd followup/solo16
python -B check_mid.py mid-fine.json
python -B cross_mid.py mid-fine.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B gen_mid.py /tmp/fine.json --step .004 --h .004 --lo 1.53 --hi 3.85 --margin 6e-6 --fraction .979 --degree 40 --trim 3e-6
~~~

## A fourth cutoff

[The four-cap witness](four.json) proves **0.022829284387080**. This uses the same long-edge prices as the finer table. The first three kernel matrices are unchanged. The fourth record embeds another set of matrices at degree 20 and cosine 0.635. It was generated by numerical contact exchange, factor repair with extra sampled maxima from the C++ scan and C verifier and the interpolating export in [refine_gram.py](refine_gram.py). The starting point of that search was an exploratory warm start. The exported matrices are the full input to the proof. Only their positive definiteness and three-angle sign are taken from the kernel test. The harmonics, shifted diagonal and two-angle conditions are checked on the actual rescaled data. [fit_kernel.py](fit_kernel.py) refits the positive harmonics. [assemble.py](assemble.py) optimizes the radial coefficients and prices together with all the new cutoffs and long-edge charges. The [first](four-primary.log) and [second](four-independent.log) replays both verify the final bound.

~~~sh
cd followup/solo16
python -B check_mid.py four.json
python -B cross_mid.py four.json
~~~

To repeat the last search steps from the exported Gram matrices, run the following commands in this directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -c 'import json;json.dump(json.load(open("four.json"))["caps"][3]["cap"],open("/tmp/matrix.json","w"))'
python -B fit_kernel.py /tmp/matrix.json /tmp/extra.json 15
python -B assemble.py /tmp/joint.json /tmp/extra.json --adjust 1
python -B check_mid.py /tmp/joint.json
~~~
