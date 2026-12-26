# Extending a projected kernel to an outer layer using harmonics

[This certificate](layers.json) gives the strict upper bound **0.022818349799942** on unrestricted 16-dimensional packing density. It uses four projected kernels, repeated with different costs, tangent parameters and outer cutoffs. The proof below extends [the common-neighbor argument](common-neighbors.md). Keep its notation, including squared lengths, and read \(P_j\) as the normalized Gegenbauer polynomial in dimension 16. Here \(P_0=1\).

## A two-region moment inequality

For a fixed cap retain the original **inner** neighbors at squared distance \(a<T\), with weight \(q(a)=a^{-k}\). At a given site let \(Z\) be the number of **outer** neighbors with squared distance \(T\le b<B\), where \(T<B<\min(2,L_1)\). Here \(L_1\) is the lowest price interval endpoint of the common-neighbor proof. A cap without a layer uses the original argument.

Take polynomials \(R=\sum h_j P_j\) and \(E=\sum m_j P_j\), both starting at \(j=0\). Put \(\eta=h_0\), \(a_0=1\), and use the cap's original positive-degree harmonic coefficients \(a_j\) for the other indices. Pad lists with zeros. Require
\[
  \begin{pmatrix}a_j&h_j\\h_j&m_j\end{pmatrix}\succeq 0 \qquad(j\ge0).
\]
In the ordered wedge sum \(U\) of (1) keep all inner-inner contributions. For each mixed wedge add \(q(a)R(x)\), with \(a\) the inner edge. For each ordered outer-outer wedge add \(E(x)\). Write \(U_+\) for the resulting sum over distinct neighbors.

The harmonic part of the proof of (1) used the nonnegative energy for each positive degree with weights \(q_i\). Replace it by the energy on the union of the two regions using the displayed matrix, with weights \(q_i\) inside and 1 outside. This energy is nonnegative by the addition theorem and the positive semidefinite matrix condition. Subtracting the diagonal now costs an extra \(m_j Z\). For degree zero the square \(W^2\) is replaced by \(W^2+2\eta WZ+m_0Z^2\ge(W+\eta Z)^2\), with extra diagonal cost \(m_0Z\). Nothing in the projected kernel or the diagonal corrections uses the outer neighbors. Thus
\[
 U_+\ge (W+\eta Z)^2-NW+AV-E(1)Z.
\]
At a tangent \(M\), the new allowance per ordered pair on \([T,B)\) is
\[
  \alpha\big(2M\eta-E(1)\big).
\]
The inner allowance, the charge multiplier \(\alpha\) and the site cost \(\alpha M^2\) are unchanged.

## Covering triangles

For an outer-outer wedge both adjacent squared lengths are below \(B\). Its cosine is at most \(c_B=1-1/(2B)\). Require \(E\le0\) on \([-1,c_B]\). For an inner-outer wedge with opposite squared length at least \(T\), the cosine is at most
\[
 w=\frac{T+B-T}{2\sqrt{TB}}=\tfrac12\sqrt{B/T}.
\]
Require \(R\le0\) on \([-1,w]\). Both bounds follow by monotonicity of the cosine in the adjacent squared lengths, which are less than two while the opposite squared length is at least one.

Only one new triangle type remains. Let \(1\le r,s<T\) be two inner squared lengths and \(T\le b<B\) the outer one. Write
\[
 x=\frac{r+s-b}{2\sqrt{rs}},\qquad y=\frac{r+b-s}{2\sqrt{rb}},\qquad z=\frac{s+b-r}{2\sqrt{sb}}.
\]
Adding the three wedge contributions and dividing by \(q(r)q(s)\) gives the required sign
\[
 p(x)-\left(1-\tfrac12(r^{-k}+s^{-k})\right) f(x)
   +s^k R(y)+r^k R(z)\le0. \tag{2}
\]
Triangles with three inner edges still use the original bivariate test. Two inner edges with the remaining squared length at least \(B\) still use the common-neighbor proof. In particular every positively charged wedge has opposite squared length at least \(L_1>B\). All other new wedges are nonpositive or covered by (2). The bound on ordered distant charges therefore applies unchanged, even for several independent copies of one cap.

## Checking the mixed sign

Both programs certify \(R'>0\) on \([1/2,c_B]\) as a convenient sufficient condition. For \(r\in[l,d],\,s\in[u,v]\), use
\[
 \frac{l+u-B}{2\sqrt{lu}}\le x\le\frac{d+v-T}{2\sqrt{dv}},\qquad
 y\le Y=\frac{d+B-u}{2\sqrt{dB}},\quad
 z\le Z'=\frac{v+B-l}{2\sqrt{vB}}.
\]
Define \(G(t)=0\) for \(t\le1/2\), otherwise \(G(t)=\max(0,R(t))\). Since \(R\le0\) up to \(w\), the last two summands in (2) total at most \(v^k G(Y)+d^k G(Z')\). The coefficient subtracted in front of \(f\) can be lowered to \(1-(l^{-k}+u^{-k})/2\) since \(f\ge0\). This leaves a univariate polynomial in \(x\) on a closed interval. Subdivide the rectangle in \(r,s\) as needed. Each verifier covers a half of the square and uses symmetry.

The [first method](layer_sign.py) uses Arb balls for the cosines and a translated power basis on the resulting interval, with further univariate subdivision when needed. The [second method](cross_layer.py) rounds each cosine outwards using integer square root, tests rational polynomial signs by Descartes transforms and subdivides both coordinates simultaneously. The independent layer check uses no floating-point arithmetic for decisions. See [the first log](layers-primary.log) and [the second log](layers-independent.log).

## Replay and search

Use the same inputs and prerequisites as in [the main proof](common-neighbors.md). Run from the repository root.

~~~sh
python -B followup/solo16/check_mid.py followup/solo16/layers.json
python -B followup/solo16/cross_mid.py followup/solo16/layers.json
~~~

[fit_layer.py](fit_layer.py) proposes the two sets of harmonic coefficients by second-order cone optimization. It uses the boundary triangle \(r=s=1,b=B\) to guide the search. An LP then polishes \(m_j\) under the matrix constraints, using additional local maxima. The optimization alone never certifies a layer. [assemble.py](assemble.py) fits the short and long radial constraints including all the layer endpoints and produces the record multipliers. The final signs and rational density comparison use only the saved data.

One reproduction of the numerical search uses the following commands with CVXPY, Clarabel, SciPy, NumPy and highspy. A trial at 1.472 was left out after the mixed triangle check failed. The saved witness is authoritative if differences in the solvers change a fit.

~~~sh
cd followup/solo16
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B fit_layer.py /tmp/l0.json --index 0 1.335 1.338 1.345 1.355 1.365 1.37 1.382 1.396 1.42
python -B fit_layer.py /tmp/l1.json --index 1 1.43 1.433 1.437 1.442 1.448 1.455 1.466 1.48 1.50
python -B fit_layer.py /tmp/l2.json --index 2 1.475 1.478 1.482 1.487 1.493 1.501 1.51 1.52
python -B fit_layer.py /tmp/l3.json --index 3 1.372 1.375 1.381 1.39 1.4 1.412 1.425 1.43 1.445
python -B assemble.py /tmp/layers.json /tmp/l?.json --prices four.json --adjust 1
~~~

## Reduced prices after the angular fit

[The sharper witness](sharp.json) lowers the bound to **0.022811620841728**. For fixed polynomials the full budget on each interval is often unnecessary. For each cap expand the univariate pair polynomial $p$ on the cosine interval in a local variable from $-1$ to $1$. The constant coefficient plus the sum of absolute values of the other coefficients bounds the polynomial above. Take the maximum across the active caps, round up, truncate below at zero and cap it by the old price. The old sign check justifies that last operation. [envelope.py](envelope.py) reduces the number of positive entries from 539 to 286. The [first](sharp-primary.log) and [second](sharp-independent.log) verifiers both recheck all signs from the new witness.

~~~sh
cd followup/solo16
python -B check_mid.py sharp.json
python -B cross_mid.py sharp.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B envelope.py /tmp/initial.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B assemble.py /tmp/updated.json --prices /tmp/initial.json --adjust 1
~~~

## Pooling the new kernels

[The five-kernel certificate](pool.json) gives **0.022785532730758**, a 0.3301% decrease from 0.022860998147921. Both the [primary](pool-primary.log) and [independent](pool-independent.log) checks pass. The 27 records repeat five sets of angular conditions with different layer endpoints and prices. The original C11 matrix and triple checker and the independent C++ verifier accept both new degree-21 kernels.

| Cosine cutoff | Projected degree | Number of records | Largest outer cutoff | Sum of costs |
|---:|---:|---:|---:|---:|
| 0.623 | 21 | 11 | 1.420 | 0.29043 |
| 0.625 | 18 | 2 | 1.382 | 0.01996 |
| 0.635 | 20 | 5 | 1.430 | 0.13706 |
| 0.650 | 18 | 6 | 1.455 | 0.20125 |
| 0.664 | 21 | 3 | 1.528 | 0.09010 |

The search used [cartesian.py](cartesian.py) to locate additional thin peaks of the three-angle polynomial and [gather.py](gather.py) to screen layers and update prices twice. [cross_mid.py](cross_mid.py) uses the two Descartes subdivisions $t=1+2u$ and $t=1/(1+2u)$ for $u\ge0$. They cover the full half-line up to its endpoints, tested separately. The earlier substitutions with unit slope converged too slowly near the left end of the last cosine interval for the 0.623 kernel.

~~~sh
cd followup/solo16
python -B check_mid.py pool.json
python -B cross_mid.py pool.json
~~~

## The four new kernels

[frontier.json](frontier.json) gives **0.022722253927403**. It uses four kernels from the new search. All seven records carry an outer layer. The [first](frontier-primary.log) and [second](frontier-independent.log) replays cover all the sign conditions. This bound uses scalar shifts throughout.

| Cosine | Degree | Power | Shift | Outer cutoffs |
|---:|---:|---:|---:|---|
| 0.635 | 21 | 15 | 0.274616 | 1.420, 1.450 |
| 0.644 | 21 | 15 | 0.284944 | 1.455, 1.470 |
| 0.653 | 20 | 16 | 0.276798 | 1.490, 1.500 |
| 0.664 | 21 | 16 | 0.273036 | 1.520 |

Several initial harmonic fits missed narrow binding constraints near the isosceles boundary. [edge_tensor.py](edge_tensor.py) adds the Bernstein coefficients at the boundary with two unit sides directly to the fitting LP. With variable longest side $v$ the scaled sign polynomial is
$$
 v^{d+2k}\left(v^{2k}p(1-v^2/2)+2p(v/2)-(1-v^{-2k})f(v/2)\right)
$$
where $d$ is the degree used by the bivariate test. Matching that degree during the fit makes the constraints sharper. The proof still uses the full triangle test.

~~~sh
cd followup/solo16
python -B check_mid.py frontier.json
python -B cross_mid.py frontier.json
~~~
