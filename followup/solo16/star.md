# A weighted count of partners in each parity class

**Theorem under review.** Every lattice packing in $\mathbb R^{16}$ has density at most
\[
 \frac{63082346495719318342}{4128705000000002477223}
 <0.015278966769416 .
\]
This is about 3.88% above the Barnes–Wall construction. The lattice and general optima remain open. The estimate improves our [first full partner bound](partner.md). We use the grouping into classes modulo twice the lattice from [Zubrilina](https://arxiv.org/abs/2610.35830) and a separate inequality for pairs whose shorter line is unique in the class.

## 1. The setup

Take any lattice $L$ of minimum one. Write $s_x=|x|^2$ and count each opposite pair of nonzero vectors as one line. Set $N=65535$, the number of nonzero classes modulo $2L$. Put $T=19/50,\ \tau=17/50$ and let $X$ consist of all lines with $s_x\le1+T$. We need $0<\tau\le T$ and $T+\tau<1$.

A class contains at most one **short** line, meaning $s_x<2$. Indeed for distinct lines in one class the half-sum and half-difference are nonzero lattice vectors, hence $s_x+s_y\ge4$. Each unordered pair $x,y$ of distinct lines in $X$ contributes to the nonzero class of $x-y,x+y$. As in [Section 1 of the partner argument](partner.md#1-parity-and-a-unique-partner), the map to unordered pairs of lines in a class is injective and includes every pair in any class whose two squared lengths are at most $2+\tau$. For normalized absolute inner product $t$ and squared lengths $r,s$ of $x,y$, write
\[
 a=r+s-2\sqrt{rs}\,t,\qquad b=r+s+2\sqrt{rs}\,t .
\]
These are the sorted squared lengths in the image. They satisfy $1\le a\le b$ and $a+b\ge4$.

We use the polynomials, Gaussian and spherical kernel from [Sections 2–3 of the partner argument](partner.md#2-a-joint-inequality) with the new [data](star.json). For clarity, write
\[
 L_j(y)=\sum_{i=0}^j\binom ji\frac{7!(-y)^i}{(7+i)!},\quad
 P(y)=\sum_j z_j L_j(y),\quad F(y)=\sum_j(-1)^j z_j L_j(y),
 \qquad H(s)=2N e^{-8s}P(16s).
\]
In the first Gram block write $G_0=\left(\begin{smallmatrix}g&c^\top\\c&M_0\end{smallmatrix}\right)$ and use $M_1,\ldots,M_5$ for the remaining blocks. With $V(s)$ the column of the first six Chebyshev polynomials of the first kind at $2(s-1)/T-1$, put
\[
 K(r,s,t)=\sum_{j=0}^5 V(r)^\top M_jV(s)\frac{C_{2j}^7(t)}{C_{2j}^7(1)},\qquad
 D(s)=c^\top V(s)+\tfrac12 K(s,s,1),\qquad
 J(s)=H(s)+D(s){\bf1}_{s\le1+T}.
\]
By the addition theorem and positive semidefiniteness,
\[
 \sum_{\{x,y\}\subset X} K(r,s,t)+\sum_{x\in X} D(s_x)\ge -g/2. \tag{1}
\]
Indeed twice the left hand side plus $g$ is a sum of nonnegative quadratic forms. For degree zero the argument of $G_0$ is $(1,\sum_x V(s_x))$. In positive degrees tensor the radial vectors with the corresponding unit harmonic vectors and sum before taking the quadratic forms.

## 2. Conditions for one class

Read the data array named `b` as $B,w_0,h,c_0,c_1,c_2,c_3$. Define
\[
 \rho(b)=\begin{cases}(1-(b-2)/\tau)^2&2\le b\le2+\tau,\\0&b>2+\tau,\end{cases}
 \quad w(a)=\sum_{j=0}^3 c_j\binom3j u^j(1-u)^{3-j},\quad u=1+(a-2)/\tau .
\]
Use $w$ only on $[2-\tau,2]$. Thus $0\le\rho\le1$. The conditions below are all checked exactly.

* $h>0,\ B>0,\ w_0>0$. For all integers $m\ge0$,
\[
 m w_0-h\binom m2\le B. \tag{2}
\]
* For $1\le a\le2-\tau$ require $J(a)\le B$. For $2-\tau\le a\le2$ and every integer $m\ge0$ require
\[
 J(a)+m w(a)-h\binom m2\le B. \tag{3}
\]
* For $b\ge2$ require $H(b)\le w_0\rho(b)$.
* For every pair with $1\le r,s\le1+T,\ t\ge0,\ a\ge1$ require
\[
 \begin{array}{ll}
 K(r,s,t)\le-h\rho(a)\rho(b)&a\ge2,\\
 K(r,s,t)+H(b)\le w(a)\rho(b)&a<2,\ b\le2+\tau,\\
 K(r,s,t)+H(b)\le0&a<2,\ b>2+\tau .
 \end{array} \tag{4}
\]
In the middle case $a\ge4-b\ge2-\tau$. At $a=2$ the first line applies.

Here is why these conditions work. For a class, sum $J$ over its lines and $K$ over the pairs in $X$ that map to this class. Let $b_i$ be the squared lengths of all the lines in this class with $2\le b_i\le2+\tau$. Write $p_i=\rho(b_i)$, and let $M$ be the number selected by independently keeping these lines with probabilities $p_i$. Then
\[
 \mathbb E M=\sum_i p_i,\qquad \mathbb E\binom M2=\sum_{i<j}p_ip_j .
\]
These identities are finite polynomial equalities, so the use of probabilities involves no probabilistic approximation.

If there is no short line, each line contributes at most $w_0\rho(b)$ and every pair in the displayed finite group is charged at least $hp_ip_j$ by (4). All other pairs contribute nonpositive values. The sum is at most $\mathbb E[w_0 M-h\binom M2]\le B$ by (2).

If there is a short line of squared length $a$, it is unique. Every $b_i$ pairs with it. For each of these lines use the middle condition of (4) to bound its contribution together with that pair by $w(a)p_i$. Each remaining long line with $b>2+\tau$ contributes at most zero, even combined with its pair with the short line if this pair occurs. The long-long pairs still give the charge $hp_ip_j$. Therefore the sum is at most $J(a)+\mathbb E[w(a)M-h\binom M2]\le B$ by (3). For $a<2-\tau$ the list of $b_i$ is empty, and we just use $J(a)\le B$.

The zero class has only nonzero vectors of squared length at least four and no image pairs. Its contribution is nonpositive. Summing over the other $N$ classes and using (1) gives
\[
 \sum_{\text{lines}}H(s)\le NB+g/2.
\]

## 3. Density and verification

For $f(x)=e^{-8s_x}P(16s_x)$ the Fourier transform is $(\pi/8)^8 e^{-\pi^2|\xi|^2/8}F(\pi^2|\xi|^2/4)$. As in [the earlier proof](partner.md#3-fourier-comparison), the checks give $F\ge0$ and $F(0)>0$. Poisson summation on $L$, accounting for both signs per line, gives
\[
 \frac{(\pi/8)^8 F(0)}{\operatorname{covol}(L)}
 \le P(0)+B+g/(2N).
\]
Multiplying the reciprocal covolume bound by the volume of a radius-$1/2$ ball gives the claimed upper bound $256(P(0)+B+g/(2N))/(8!\,F(0))$.

Reproduce the two checks using Python with python-flint and NumPy.

~~~sh
python -B star_check.py
python -B star_cross.py
~~~

Both programs bound the integer counts by the fact that the forward difference of $mv-h\binom m2$ is $v-mh$, where $v$ is at most $\max(w_0,c_0,c_1,c_2,c_3)$. For the fixed data ten counts plus zero suffice. The array `chi` divided by its first entry gives the Bernstein coefficients of $\rho(2+\tau u)$ on $0\le u\le1$. The programs verify the radial conditions on each closed piece and the sign of the physical polynomial on the ray $s\ge2+\tau$.

The [first check](star_check.py) uses the polynomial routines in [partner_check.py](partner_check.py) and the [second check](star_cross.py) uses [partner_cross.py](partner_cross.py) and [even_check.py](even_check.py). See [the detailed explanation of the two covers](partner.md#4-checking-the-continuum). For (4), split at $b=2+\tau$ and $a=2$. Substitute $a=2(r+s)-b$ into the prescribed polynomials on each piece. The first check uses the alternating radial Taylor brackets of degrees 152 and 153. The second uses a positive exponential through degree 114, with $8s\le20$ on the finite intervals. They use the two different methods of bounding $H(b)$ on pair domains from the preceding proof. The first covers [245 boxes](star.log), the second [168 boxes](star-cross.log). Exact comparisons use only the fixed data, not the floating-point fit.

The [search](star_search.py) additionally uses [partner_search.py](partner_search.py), [even_probe.py](even_probe.py), SciPy and CVXPY with Clarabel. An equivalent invocation for this trial is

~~~sh
OPENBLAS_NUM_THREADS=1 python -B star_search.py 37 5 6 6 .38 trial .34 3 1 2
~~~

As usual, solver rounding can change the output. Verify the resulting file before drawing any conclusion about a fresh search.

## 4. Higher degree

Without changing the proof we can take 69 as the largest Laguerre index. The [new data](star69.json) give
\[
 \frac{2505773483548688618}{164097972972972808875}<0.015269984376720 .
\]
The same two verifiers take the filename as an argument. See [the first log](star69.log) and [the second log](star69-cross.log). For the search replace the first argument 37 by 69. The 37-degree version above is available for a lower-degree comparison.
