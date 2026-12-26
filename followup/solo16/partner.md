# A length and angle bound for 16-dimensional lattice packings

**Theorem under review.** Every lattice packing of balls in $\mathbb R^{16}$ has density at most
\[
 \frac{3288542673274638048487}{206435249999999917425900}
 <0.015930141161816 .
\]
This theorem assumes only the packing condition and the lattice property. It leaves a gap to the Barnes–Wall density $\pi^8/(16\cdot 8!)\simeq 0.01470816$. For comparison, Table 1 of [Zubrilina](https://arxiv.org/abs/2610.35830) gives $0.0187461206$ by bounding contributions in classes modulo twice the lattice. We combine such classes with spherical harmonics on *other*, shorter lattice vectors. This improves the [first pair bound](residue.md).

## 1. Parity and a unique partner

Normalize the lattice $L$ to have minimum distance one. Balls have radius $1/2$. By a line we mean an opposite pair $\{\pm x\}$ of nonzero lattice vectors. We keep multiples distinct. By its class we mean $x+2L$. There are $N=65535$ nonzero classes. Write $s_x=|x|^2$. Distinct lines in the same class satisfy
\[
 s_x+s_y\ge4,\qquad 2|x\cdot y|\le s_x+s_y-4
\]
since their half-sum and half-difference are nonzero lattice vectors. In particular there is at most one line below squared length 2 in a class.

Use the weight
\[
 R(s)=\begin{cases}
 16&1\le s<7/4,\\
 97-48s&7/4\le s<2,\\
 9-4s&2\le s\le9/4,\\
 0&s>9/4.
 \end{cases}
\]
It has sum at most 16 on any one class by [the rank argument in Section 1 of the first pair bound](residue.md#1-normalization-and-a-first-weight). Here are details. Count the $m$ lines through $9/4$. A line below $7/4$ would be alone. Otherwise put $a_i=(s_i-2)_+$ and $d=\max_i(2-s_i)_+$, assuming $m>0$. At least $m-1$ of the $a_i$ are $\ge d$. For $m\le16$ the sum is at most $m+(48-4(m-1))d\le16$ since $d\le1/4$. For $m>16$ the absolute normalized pairings are at most $(a_i+a_j)/4$, by raising both squared lengths to at least 2 in the increasing ratio $(s_i+s_j-4)/(2\sqrt{s_i s_j})$. The trace of the square of the normalized Gram matrix then gives
\[
 m^2/16\le m+(m-1)\sum_i a_i^2/4.
\]
So $m\le16+4\sum_i a_i^2\le16+\sum_i a_i$, and the weight is at most $16-3\sum_i a_i+48d\le16$.

Let $T=41/100$ and let $X$ contain all lines of squared length at most $1+T$. For $x,y$ distinct in $X$, put $r=s_x,\ s=s_y,\ t=|x\cdot y|/\sqrt{rs}$. The pair of lines $x-y,x+y$ lies in one nonzero class. Its sorted squared lengths are
\[
 a=r+s-2\sqrt{rs}\,t,\qquad b=r+s+2\sqrt{rs}\,t .
\]
The two lines are distinct and nonzero. The class cannot be zero since $r+s<4$. This map on unordered pairs is injective, with inverse given by half-sum and half-difference modulo signs and order. Every pair of distinct lines of one class with $b\le2+T$ occurs, since the two squared lengths in its inverse sum to $(a+b)/2\le2+T$ and are at least one individually.

Most importantly, **among pairs with $a<2$ the longer line occurs at most once**. Indeed $b>2$ and the shorter line is uniquely determined by the class of the longer one. This remains true for $b$ arbitrarily far beyond $2+T$.

## 2. A joint inequality

For the data $(\beta,\gamma_1,\dots,\gamma_j)$ named `b` in [partner.json](partner.json) and pairs $(\tau_i,u_i)$ named `terms`, put $v_i=(u_i+1)/2$ and
\[
 W(s)=\beta R(s)+\sum_i\gamma_i
  \left(v_i{\bf1}_{[1,2-\tau_i)}(s)+{\bf1}_{[2-\tau_i,2+\tau_i]}(s)\right),
 \quad C=16\beta+\sum_i v_i\gamma_i,\qquad
 q(b)=\sum_{i:b\le2+\tau_i}\frac{\gamma_i}{u_i}.
\]
All multipliers are nonnegative, $0<\tau_i\le1/4<T$, and the $u_i$ are positive integers. If $k$ lines in a class have squared length at most $2+\tau_i$, their contribution inside the parentheses is at most $v_i+\binom k2/u_i$. Indeed a line below $2-\tau_i$ is alone in that range, and otherwise $(k-u_i)(k-u_i-1)\ge0$. The zero class has no lines in the support of $W$. By the pair map,
\[
 \sum_{\text{lines}} W(s)\le NC+\sum_{\{x,y\}\subset X} q(b). \tag{1}
\]

Write $V(s)$ for the column of Chebyshev polynomials of the first kind of degrees 0 through 5 at $2(s-1)/T-1$. Use the matrices in `G` of the data. The first is a block matrix
\[
 G_0=\begin{pmatrix}g&c^\top\\c&M_0\end{pmatrix}
\]
and the rest are $M_1,\ldots,M_p$, $p=6$. Write $P_j^{(16)}(t)=C_j^7(t)/C_j^7(1)$ for the normalized Gegenbauer polynomials. Put
\[
 K(r,s,t)=\sum_{j=0}^p V(r)^\top M_j V(s)P_{2j}^{(16)}(t),
 \qquad D(s)=c^\top V(s)+\tfrac12 K(s,s,1).
\]
Positive semidefiniteness of all these matrices and the spherical harmonic addition theorem give
\[
 -\sum_{\{x,y\}\subset X} K(r,s,t)\le g/2+\sum_{x\in X}D(s_x). \tag{2}
\]
For degree zero apply $G_0$ to $(1,\sum_x V(s_x))$. In higher degrees use the tensor products of the radial vectors with the unit harmonic vectors, and sum over ordered pairs including the diagonal. Evenness makes the choice of representatives irrelevant.

Suppose $H$ is a rapidly decreasing function of squared length satisfying the following two inequalities,
\[
 H(s)+D(s){\bf1}_{s\le1+T}\le W(s)\qquad (s\ge1), \tag{3}
\]
\[
 K(r,s,t)+q(b)+{\bf1}_{a<2}\bigl(H(b)-W(b)\bigr)\le0
 \quad(1\le r,s\le1+T,\ 0\le t,\ a\ge1). \tag{4}
\]
Sum (3) over every line. For each of the distinct longer lines in the unique-partner observation we can keep its actual value $H(b)$ instead of $W(b)$, since $b>2$ places it outside $X$. Hence (1) gives
\[
 \sum_{\rm lines} H+\sum_X D\le NC+\sum_{\{x,y\}\subset X}
   \bigl(q(b)+{\bf1}_{a<2}(H(b)-W(b))\bigr).
\]
By (4) and (2) we conclude
\[
 \sum_{\rm lines} H\le NC+g/2. \tag{5}
\]
This deduction permits the longer line to lie in the support of $W$, even in the part with a pair charge. At $a=2$ we take no discount.

## 3. Fourier comparison

Use the `z` array to form
\[
 B_j(y)=\sum_{i=0}^j\binom ji\frac{7!(-y)^i}{(7+i)!},\quad
 P(y)=\sum_j z_j B_j(y),\quad F(y)=\sum_j(-1)^j z_jB_j(y).
\]
Take $f(x)=e^{-8s}P(16s)$ with $s=|x|^2$, and $H(s)=2N f(x)$. The transform in the $e^{-2\pi i x\cdot\xi}$ convention is
\[
 \widehat f(\xi)=(\pi/8)^8e^{-\pi^2|\xi|^2/8}F(\pi^2|\xi|^2/4)
\]
by the Laguerre generating function, as in [Section 7 of the one-gap proof](onegap.pdf). Both verifiers establish (3), (4), the matrix signs and $F\ge0$ on $[0,\infty)$ with $F(0)>0$. Poisson summation and (5) give
\[
 \frac{(\pi/8)^8 F(0)}{\operatorname{covol}(L)}
 \le P(0)+C+\frac{g}{2N}.
\]
Multiplying the resulting reciprocal covolume bound by the volume of a ball of radius $1/2$ gives the claimed rational value
\[
 \frac{256}{8!\,F(0)}\left(P(0)+C+\frac g{2N}\right).
\]

## 4. Checking the continuum

Run these commands in the directory containing the [certificate](partner.json). Both checks use Python 3, python-flint and NumPy. Neither calls a numerical optimizer.

~~~sh
python -B partner_check.py
python -B partner_cross.py
~~~

[First check](partner_check.py) and [output](partner.log). Test the Gram matrices by leading minors, and use the Laguerre recurrence for both polynomials. Prove the signs on the Fourier ray and the physical tail $s\ge9/4$ by repeatedly mapping the intervals $[0,1]$ and $[1,\infty)$ back to the positive ray and testing ordinary coefficients. For (3), test both products with the alternating Taylor brackets through degrees 142 and 143 for $e^{-8s}$ on each piece of the weight, including both one-sided limits.

For (4), use $U=b-2,\ L=r+s-2,\ z=(r-s)^2$. Thus
\[
 t^2=\frac{(U-L)^2}{(2+L)^2-z},\qquad
 0\le z\le\min(L,2T-L)^2 .
\]
Clear the positive denominator to power $p$. The radial part is symmetric, hence polynomial in $L,z$. At each $0\le U\le1+4T$ take
\[
 \begin{array}{ll}
 U/2\le L\le\min(U,2T)&(a\ge2),\\
 \max(0,(U-1)/2)\le L\le\min(U/2,2T)&(1\le a\le2).
 \end{array}
\]
Split at $L=T$ and at all changes of affine endpoints, charge and weight in $U$. Each remaining domain is the image of a unit cube, interpolating first $U$, then $L$, then $z$ within their respective limits. The upper bound for $H(2+U)$ is Taylor through degree 214 for the exponential, with absolute error bounded by the first omitted monomial at $3+4T$ times the absolute sum bound on $2NP$. After substitution on each interval add the absolute sum of any discarded coefficients and round the rest upward. This gives a polynomial majorant on the unit interval.

On each cube transform the power basis to the tensor Bernstein basis by exact integers after clearing positive denominators and multiplying by factorials. Scale by a common positive number to maximum absolute value $2^{59}$ and round down. Subdivide by half using de Casteljau averages rounded down. These are lower bounds on the scaled Bernstein coefficients. All signed 64-bit sums and differences have magnitude at most $2^{60}$. Nonnegative lower bounds prove the inequality. The log records 498 final boxes.

[Second check](partner_cross.py) with [even_check.py](even_check.py) and [output](partner-cross.log). Test the matrices by Schur complements. Form the Laguerre coefficients by the binomial formula, check rays by ordinary integer Bernstein subdivision after rational substitution, and multiply (3) by $e^{8s}$ with a geometric tail estimate past degree 110.

For (4) intersect half-planes directly in $(a,b)$ using $1\le a\le b,\ 4\le a+b\le4+4T$. Split at $a=2$, $a+b=4+2T$ and the $b$ breakpoints. Sweep each polygon between consecutive vertex heights in $b$, interpolate $a$ between its affine bounds, then fill $r\le s$ with $r+s=(a+b)/2$ and $r,s\in[1,1+T]$. This time substitute the two squared lengths directly in the kernel, with the explicit binomial formula for each Gegenbauer polynomial. At a midpoint $m$ of a $b$ interval, bound $e^{-8m}$ by reciprocals of bounds for $e^{8m}$. Expand the displacement exponential through degree 36 on $|8(b-m)|\le2$ using $e^2<9$ in the remainder. Include truncation and rounding errors as absolute majorants. For the resulting cube polynomials map each variable to $y/(1+y)$, clear positive denominators and test ordinary coefficients. To split in one variable substitute $y/(2+y)$ and $1+2y$ and clear denominators again. This check uses unbounded integers throughout and covers 453 final boxes.

The two covers check both sides of the discontinuities. The first includes the condition without a discount at $a=2$, and the charge at $b=2+\tau_i$ is tested from below. At intersections of these faces the same choice is available by approaching within $a\ge2$ and $b\le2+\tau_i$.

## 5. Search

The [optional floating-point search](partner_search.py) uses [even_probe.py](even_probe.py), CVXPY with Clarabel, NumPy and SciPy. It adds constraints at numerical local maxima and rounds the final matrices and coefficients. For this experiment the command was equivalent to

~~~sh
OPENBLAS_NUM_THREADS=1 python -B partner_search.py 43 6 6 6 .41 trial .18,.21,.23 11 12
~~~

Results may depend on the solver build. Some of the initial trials passed a fine search mesh while failing on the full domain. Only the exact checks on the fixed file above are used for the theorem.
