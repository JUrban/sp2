# Independent spherical checks

[Source](caps.py) · [Integer subdivision](triple.cpp) · [Replay](caps.log)

The 88 cap files are rational witnesses. I reconstructed the requisite polynomials directly from the files. The check here uses integer and rational arithmetic throughout. It bypasses the production C11 verifier's fixed precision construction, floating-point error accounting, choices of subdivision axes and intermediate optimization tests. I also ran the original C11 checks via [counts.py](../a09/counts.py). All ordered lists of squared thresholds and counts agree.

## Reduction to three polynomial signs

Let the code have size \(N\ge 1\), put \(m=N-1\), and let \(M\) be the proposed integer upper bound. Off-diagonal inner products are in \([-1,\sigma]\). Write \(P_j\) for the normalized Gegenbauer polynomial in ambient dimension \(n\) and \(C_j^\lambda\) for the unnormalized polynomial. For an ordered triple of points \((x,y,z)\), write \((u,v,t)=(x\cdot y,x\cdot z,y\cdot z)\).

The data provide nonnegative \(a_j\) starting at degree one, positive definite \(b\) of size two and positive definite \(G_k\) of size \(d+1-k\). For a real symmetric matrix \(G\) the code verifies that every coefficient of \(\det(XI+G)\) is strictly positive. This excludes every nonpositive eigenvalue. The size-two test uses the first diagonal and determinant directly.

Let \(V_k(u)\) have components \(C_j^{(n-2)/2+k}(u)\) for \(0\le j\le d-k\). With \(w=(1-u^2)(1-v^2)\) define

\[
 H_k=w^{k/2} P_k^{[n-1]}((t-uv)/\sqrt w),\qquad
 W(u,v,t)=\sum_k H_k V_k(u)^\top G_k V_k(v).
\]

The bracketed superscript denotes the ambient dimension. The polynomial extension of \(H_k\) has \(H_0=1\), \(H_1=t-uv\) and

\[
 (k+n-3)H_{k+1}=(2k+n-3)(t-uv)H_k-k w H_{k-1}.
\]

For fixed \(x\), this is a positive semidefinite kernel on \(y,z\) by the addition theorem in the orthogonal complement of \(x\). Each feature uses the factor \((1-u^2)^{k/2}\), with the zero projection assigned the zero feature in positive degree. Degree zero needs no projection. Tensoring with Gram vectors for \(G_k\) proves positivity for \(W\). As \(W\) is symmetric in its first two arguments, averaging the three anchor choices gives a symmetric polynomial \(S\), whose sum over all ordered triples is nonnegative.

Add the following three nonnegative quantities.

* The sum of \(S\) over all ordered triples divided by \(N\).
* The sum of \(\sum_j a_j P_j\) over all ordered pairs divided by \(N\).
* The quadratic form of \(b\) at \((1,m)\).

The common diagonal contributes \(A=b_{00}+\sum_j a_j+S(1,1,1)>0\). For each repeated-point pattern, distributing the remaining terms gives \(m\) times the mean over distinct pairs of

\[
 R(u)=2b_{01}+b_{11}+\sum_j a_j P_j(u)+3S(u,u,1).
\]

Indeed each ordered pair with one point repeated contributes in three positions of the singleton. The remaining \(m(m-1)\) terms per root have mean integrand \(T=b_{11}+S\). This allocation accounts for \(m^2 b_{11}\) exactly. If \(R<-A/M\) and \(T\le0\) on feasible arguments, then \(m\ge M\) gives a strictly negative total. Thus \(N\le M\).

The pair test checks \(-R-A/M>0\) after mapping the interval to \([0,1]\). For a polynomial \(p\) of degree \(e\), the coefficients of \((1+x)^e p(1/(1+x))\) suffice if all positive, together with the value at zero. Otherwise the program bisects exactly and clears powers of two. This avoids computing a separate numerical extremum of the pair polynomial.

## Three-variable subdivision

The domain lies in \([-1,\sigma]^3\) with determinant
\(D=1+2uvt-u^2-v^2-t^2\ge0\). By symmetry one may further impose \(u\le v\le t\). The degree in each variable is at most \(d\). The exact matrix mapping powers into degree-\(d\) Bernstein coefficients has entries

\[
 B_{ij}=\frac{[z^j](1-z)^{d-i}(1+\sigma z)^i}{\binom dj}.
\]

This is the polarization of the monomial of degree \(j\) on the two endpoints. Matrix multiplication over integers after clearing denominators applies this transform along each of three axes, cycling axes after each pass. The initial data given to the C++ routine are integer lower bounds on the coefficients of \(-2^p T\) by exact floor division. Each individual rounding inequality is checked. The cap is passed as the integer \(2^{53}\sigma\), with equality checked.

Every coefficient used in the recursive test remains a lower bound for a common positive multiple of \(-T\). Midpoint de Casteljau subdivision uses downward rounded averages of integers. Each step reads the two exterior faces, replaces adjacent planes by their averages and continues until the last plane. This gives both child tensors, with cyclic axis rotation. A common shift to smaller integers also rounds down. Coordinates are kept on a dyadic grid and midpoint integrality is asserted. Unsorted boxes are skipped only when an ordering inequality is strictly impossible. A box closes directly if every lower bound is nonnegative.

Other boxes may close by finding a common nonnegative multiplier \(\lambda\) for which the coefficient lower bounds exceed \(\lambda\) times corresponding upper bounds on a positive multiple of \(D\). The Bernstein basis is nonnegative, so this suffices at every feasible point. The test reduces each lower bound by a common downward shift and caps large positive entries, obtaining integers \(z\). For determinant upper bounds \(D'\), the inequalities \(z>\lambda D'\) are intersected by rational cross multiplication. A negative or zero \(z\) requires \(D'<0\) and supplies a lower bound, a positive \(D'\) supplies an upper bound. The lower bound begins at zero, the upper bound at infinity. A nonempty open interval suffices.

Here are the rounding and size details in [triple.cpp](triple.cpp).

* Write \(g=2^{40}\). Endpoints in \([-1,\sigma]\) are rounded downward on the grid of step \(1/g\). In degree \(d\) the linear coefficient is the mean of \(d-i\) left and \(i\) right endpoints. The quadratic coefficient is the mean of products on distinct ordered pairs of this list. One final truncation in each formula gives absolute errors bounded by \(2/g\) and \(3/g\), respectively. All endpoints and linear approximations have magnitude at most one.
* The error in \(2uvt\) is at most \(12/g\) by telescoping. The three quadratic errors sum to at most \(9/g\). Adding 21 to the scaled determinant and taking a ceiling for the product term therefore gives an upper bound on \(gD\) coefficientwise.
* The original entries are in \([-2^{126},2^{126})\), and narrowed entries in \([-2^{62},2^{62})\), so averaging sums fit. Signed right shifts round toward minus infinity in C++20. The verified degree bound is 40. Endpoint and square calculations use fewer than 100 magnitude bits. The largest absolute triple product before rescaling is at most \(2^{121}\), plus less than \(2^{80}\) for ceiling. Determinant bounds have magnitude below \(2^{43}\) and ratio numerators are at most \(2^{62}\), so the ratio comparisons fit signed 128-bit arithmetic.
* Every unresolved box is split into both closed children. A depth or work limit is a hard failure. The code requires a little-endian platform with signed 128-bit integer support.

## Application and the 9D citation

For adjacent squared distances \(u,v\in[1,\tau)\), the angle cosine is bounded by \((u+v-1)/(2\sqrt{uv})\). This increases in both variables since \(\tau=1/[2(1-\sigma)]<2\). At \((\tau,\tau)\) it equals \(\sigma\). Thus the verified code bounds apply pointwise to each root. Every threshold in the audited witnesses is below the short/long split.

There are no cap files for 9–11D. Only 9D uses a count in this range. [De Laat, de Oliveira Filho and Vallentin, §6 and Table 2](https://arxiv.org/pdf/1206.2608#page=29) give 373 for the average degree at \(\varepsilon=0.003013\) in the graph on centers at distances in \([1,1+\varepsilon)\). Their statement of rigor immediately precedes the table. The smaller cutoff \(1.003012\) is admissible by inclusion. For periodic packings one may first take finite blocks of periods, losing only boundary pairs in the limit. No pointwise estimate is needed for this application. I checked the [local source](../../papers/arxiv_1206.2608.pdf) and did not rerun this published SDP.
