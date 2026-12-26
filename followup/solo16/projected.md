# Pooling the angular prices and projecting the common centers

[projected.json](projected.json) proves that the occupied volume fraction in 16 dimensions is less than **0.022714689858780**. The four angular kernels are the ones in [frontier.json](frontier.json). They have 29 different layer and tangent records. The packing proof starts from [the common-neighbor inequality](common-neighbors.md) and [the harmonic layer construction](layers.md), and makes the following changes.

## Pooling before counting

As before \(a,b,d\) are squared distances, \(x=(a+b-d)/(2\sqrt{ab})\), \(y=2(1-x)\). Only a wedge with inner adjacent edges and a missing opposite edge needs a positive payment. For each record \(i\) keep the pointwise requirements
\[
 p_i\le0\ \text{outside the price intervals for }x\le1/2,\qquad
 p_i\le \tfrac12(1-(1+h)^{-k_i})f_i\ \text{inside}.
\]
Suppose at least one of the wedges at an ordered pair of endpoints and a given center needs a positive payment. The earlier argument gives \(ab<1+h\) and \(d\ge y\ge L_1\). Require \(1+h<\min_i T_i\). Then \(a,b\) are inner for **every** record, and \(d\) exceeds every outer cutoff. Thus all those terms at this center are available together, including the negative ones. None has already been used for cyclic cancellation.

Put \(t=1/(ab)\), \(k_*=\min_i k_i\), and \(\Lambda=\sum_i\alpha_i>0\). Dropping the nonpositive diagonal corrections gives the upper estimate
\[
 t^{k_*}\sum_i \alpha_i t^{k_i-k_*}p_i(x).
\]
On each interval \(L_j\le y\le R_j\) it suffices to check
\[
 \Lambda^{-1}\sum_i \alpha_i t^{k_i-k_*}p_i(x)\le b_j
 \quad\text{for }1/(1+h)\le t\le1.
\]
Indeed \(b_j\ge0\) and \(t^{k_*}\le1\). The programs convert the left side to the Bernstein basis in \(t\) and bound each coefficient as a polynomial of \(x\). With the powers 15 and 16 this is just a check at both endpoints. The more general conversion in the first program uses degree elevation of the binomial expansion in \(u,1-u\) after writing \(t=t_0(1-u)+u\). The second expands in powers of \(u\) first. Both give convex combinations of the coefficient polynomials.

## Projecting to fifteen dimensions

Only centers with a positive pooled charge need be counted. Write \(e=ab-1\). For \(y\le2\) one has \(d-y\le a+b-2\le e\). For \(y\ge2\) use \(2(\sqrt{1+e}-1)\le e\) to obtain
\[
 0\le d-y=(a+b-2)+(y-2)(\sqrt{1+e}-1)\le ey/2 .
\]
Thus the radial test for bin \(j\) is needed only on
\([L_j,R_j+h\max(1,R_j/2)]\).

As in the original proof choose a bin of largest \(b_j\) among those whose extended radial intervals contain the actual \(d\). Every contributing center has squared distance at most
\[
 H_j=(2+h)/2-L_j/4
\]
from the midpoint. Project perpendicular to the endpoint line through the midpoint. The coordinate along the line is \(\pm(a-b)/(2\sqrt d)\). Its absolute value is at most \(h/(2\sqrt{L_j})\). Any two projections therefore have squared separation at least \(1-h^2/L_j>0\). Rescale to unit separation. We get a configuration in a 15-dimensional ball with squared radius at most
\[
   \widehat H_j=\frac{H_j}{1-h^2/L_j}.
\]
Use the same linear, quadratic and cubic polynomials as in the earlier bound, now with dimension 15, using \(\widehat H_j\). Both programs check the coefficient signs required for this choice. The primary program checks the formulas with \(1/15\) as the quadratic mean and \(3/17\) in the linear part of the expansion of \(x^3\). The other expands each candidate directly. This proves an upper bound \(K_j\) for the number of contributing centers. As before the total charge for one ordered pair is at most \(\Lambda K_j b_j\).

## Reproduction

The saved matrices are all embedded in the witness. The usual compiler and python-flint prerequisites and unpacked replay inputs apply. See [the primary log](projected-primary.log) and [the independent log](projected-independent.log).

~~~sh
cd followup/solo16
python -B check_mid.py projected.json
python -B cross_mid.py projected.json
~~~

[fit_layer.py](fit_layer.py) also samples the mixed triangle bounds on a mesh, then [gather.py](gather.py) screens the full continuous inequalities and refits the radial weights. Finally [blend.py](blend.py) fixes the relative multipliers, computes the pooled prices on a fourfold refinement of the partition, and solves for the radial test function and one overall multiplier. The envelope uses a local polynomial expansion and the sum of absolute values of its nonconstant coefficients. None of the search, mesh choices, proposed prices or previous numerical estimates is assumed correct in replay.
