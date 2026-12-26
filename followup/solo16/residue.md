# A lattice upper bound in dimension 16 from pairs in residue classes

**Theorem under review.** For every lattice packing of equal balls in $\mathbb R^{16}$,
\[
 \Delta^{\rm lat}_{16}<0.018294781946800.
\]
There are no restrictions on the lengths beyond the packing condition. The Barnes–Wall density is about $0.01470816$. This estimate is restricted to lattice packings.

For comparison, [Nina Zubrilina, Improved lattice-packing bounds in small dimensions](https://arxiv.org/abs/2610.35830), Table 1, gives $0.0187461206$. We use the idea of bounding the positive contribution of a Fourier function by grouping lattice vectors modulo twice the lattice. Our additional constraint counts pairs across all the classes together. The choice of polynomial and the exact checks below are independent of the certificates in that paper.

## 1. Normalization and a first weight

Use minimum center distance one, so the ball radius is $1/2$. Let $L$ be the lattice, and put $N=2^{16}-1=65535$. Count opposite pairs $\{\pm v\}$ of nonzero lattice vectors, with each pair called a line. Only squared lengths $s=|v|^2\le9/4$ will be used in the counts. Such vectors are primitive, and the zero class modulo $2L$ has none.

Consider two different lines in the same class. The half-sum and half-difference are nonzero lattice vectors. Consequently
\[
 s_i+s_j\ge4,\qquad
 \left|\frac{v_i\cdot v_j}{\sqrt{s_i s_j}}\right|
 \le\frac{s_i+s_j-4}{2\sqrt{s_i s_j}}.
\]
There can be at most one line with $s_i<2$. The following continuous pieces, with the jump at $7/4$ as indicated, give a weight on squared lengths,
\[
 R_0(s)=
 \begin{cases}
 16&1\le s<7/4,\\
 1+48(2-s)&7/4\le s<2,\\
 1-4(s-2)&2\le s\le9/4,\\
 0&s>9/4 .
 \end{cases}
\]
Each class has weight at most 16.

Indeed, write $m$ for the number of lines counted in the class. If there is a line below $7/4$ then it is alone. Otherwise let $a_i=(s_i-2)_+$ and let $d=(2-\min s_i)_+$ when $m>0$. Each of the other $m-1$ lines has $a_i\ge d$ if $d>0$. For $m\le16$, the total weight is at most $m+(48-4(m-1))d\le16$, using $0\le d\le1/4$. For larger $m$ bound the absolute normalized pairings by $(a_i+a_j)/4$, since raising each $s_i$ to at least 2 can only increase the preceding ratio. If $G$ is the normalized Gram matrix, then
\[
 \frac{m^2}{16}\le\operatorname{tr}G^2\le m+\frac{m-1}4\sum_i a_i^2.
\]
In particular $m\le16+4\sum_i a_i^2$. The total weight is
\[
 m-4\sum_i a_i+48d\le16-3\sum_i a_i+48d\le16 .
\]

## 2. Pairs in one class give nearly orthogonal lines

Put $\tau=3/50$. In each class $D$ write $k_D$ for the number of lines with $s\le2+\tau$. Consider
\[
 \mathcal P=\sum_D\binom{k_D}2.
\]
Each pair in this count maps to the two lines represented by $x=(v_i+v_j)/2,\ y=(v_i-v_j)/2$. The two output lines are distinct, and the map is well-defined and injective on unordered pairs of lines. The inverse takes the sum and difference up to signs and order. The output satisfies
\[
 1\le |x|^2, |y|^2\le1+\tau,\qquad
 |x\cdot y|\le\tau/2.
\]
Indeed the two squared lengths sum to at most $2+\tau$, and $|x\cdot y|=|s_i-s_j|/4$, with both $s_i,s_j\in[2-\tau,2+\tau]$.

Write $X$ for the set of lines with $1\le s\le1+\tau$, $n=|X|$ and $D_1=\sum_{x\in X}(|x|^2-1)$. We will bound
\[
 \mathcal P\le A+Bn+C D_1. \tag{1}
\]
The cost of enlarging the interval to $1+\tau$ is thereby assigned to the individual squared lengths, which will matter in the final Fourier comparison.

## 3. Spherical estimate with a length correction

Use the normalized Gegenbauer polynomials $P_j$ for dimension 16. The matrices of their values on unit vectors are positive semidefinite by the addition theorem for spherical harmonics. For distinct members of $X$ their normalized inner product $t$ satisfies
\[
 |t|\le\frac{s_i+s_j-1}{2\sqrt{s_i s_j}}\le h=1-\frac1{2(1+\tau)}.
\]
The first inequality uses $|x_i\pm x_j|\ge1$, and the right side before maximization increases in both variables on this interval. In particular $n<6000$. For this apply the polynomial
\[
 t^2(t^2-1/16)^2(t^2-h^2).
\]
Its harmonic coefficients $c_j$ are strictly positive in even degrees zero through eight, and $\sum c_j/c_0<6000$. Its sign off the diagonal gives the claim.

Set $a=47/1000$, $V=2700$ and use the even polynomials
\[
 M(t)=(1-4t^2)(1-t^2/a)^2,\qquad
 Q(t)=4t^2(1-t^2/a)^2 .
\]
For $\sigma_i=s_i-1$ the quantity
\[
 M(t)+(\sigma_i+\sigma_j)Q(t)
\]
is nonnegative off the diagonal. Indeed with $d=\sigma_i+\sigma_j$ we have $4t^2\le(1+d)^2/(s_i s_j)\le1+d$ and hence $4(1-d)t^2\le1$. For any pair in the image from Section 2, $|t|\le\tau/2$ and the quantity is at least
\[
 \gamma=(1-\tau^2)(1-\tau^2/(4a))^2>0 .
\]

Write $M=\sum m_jP_j,\ Q=\sum q_jP_j$ with $j=0,2,4,6$. All four $m_j$ are negative. Define
\[
 T(t)=\sum_j \frac{q_j^2}{-m_j}P_j(t)=\sum_{i=0}^3 T_i t^{2i},\qquad
 H=\sum_i\max(0,T_i) h^{2i}.
\]
Thus $T(t)\le H$ on all pairs of distinct lines. Take unit harmonic vectors $Y_j(i)$ with inner products $P_j(t)$, using $Y_0=1$, and form $U_j=\sum_iY_j(i),\ W_j=\sum_i\sigma_iY_j(i)$. For $j>0$, completing the square gives
\[
 m_j\|U_j\|^2+2q_j\langle U_j,W_j\rangle
 \le (q_j^2/(-m_j))\|W_j\|^2 .
\]
For $j=0$ apply the same bound after replacing $U_0=n$ by $n-V$ in the square. The extra terms on the right are
$-m_0 V^2+2m_0 Vn+2q_0 VD_1$.
Moreover
\[
 \sum_j(q_j^2/(-m_j))\|W_j\|^2
  =\sum_{i,j}\sigma_i\sigma_j T(t_{ij})
  \le \tau(T(1)+6000H)D_1 .
\]
Here the diagonal uses $\sigma_i^2\le\tau\sigma_i$, and off the diagonal $D_1<6000\tau$. On summing the length-corrected polynomial over all ordered pairs, subtract the diagonal $M(1)n+2Q(1)D_1$ and divide by $2\gamma$. This proves (1) with
\[
 A=\frac{-m_0 V^2}{2\gamma},\qquad
 B=\frac{2m_0V-M(1)}{2\gamma},\qquad
 C=\frac{2q_0V-2Q(1)+\tau(T(1)+6000H)}{2\gamma}.
\]

## 4. Combining the weights

Put $u=12,\ v=(u+1)/2$. For any integer $k\ge0$,
\[
 k\le v+\binom k2/u
\]
by $(k-u)(k-u-1)\ge0$. Use the weight
\[
 R_1(s)=
 v{\bf1}_{[1,2-\tau)}(s)+{\bf1}_{[2-\tau,2+\tau]}(s)
 -\frac{B+C(s-1)}u{\bf1}_{[1,1+\tau]}(s).
\]
A line below $2-\tau$ is the only one in its class up to $2+\tau$. Hence the first two terms together contribute at most $v+\binom{k_D}2/u$ in each class. Summing and applying (1) gives
\[
 \sum_{\text{lines}} R_1(s)\le Nv+A/u .
\]
In particular the correction on the shortest interval can make $R_1$ negative. It is important to keep the sign in the radial comparison.

## 5. Fourier calculation

Use the [integers](residue.json) $z_j,b,c$ and write $s_0=16$. The positive numbers $b,c$ are the multipliers of the two weights. In the normalized Laguerre basis let
\[
 B_j(y)=\sum_{i=0}^j\binom ji\frac{(-y)^i 7!}{(7+i)!},\qquad
 P=\sum_{j=0}^{65}z_jB_j,\quad F=\sum_{j=0}^{65}(-1)^j z_j B_j.
\]
Then $f(x)=e^{-s_0|x|^2/2}P(s_0|x|^2)$ has Fourier transform
\[
 \widehat f(\xi)=(2\pi/s_0)^8 e^{-2\pi^2|\xi|^2/s_0} F(4\pi^2|\xi|^2/s_0)
\]
by the generating function in [Section 7 of the one-gap proof](onegap.pdf). The exact checks give $F\ge0$ on $[0,\infty)$, $F(0)>0$, and for $s=|x|^2\ge1$,
\[
 2N f(x)\le bR_0(s)+cR_1(s).
\]
Summing over lines and applying Poisson summation on $L$ gives
\[
 \widehat f(0)/\operatorname{covol}(L)
 \le P(0)+b\cdot16+c(v+A/(uN)).
\]
Multiplying the reciprocal covolume bound by the volume of a ball of radius $1/2$ proves
\[
 \Delta_{16}^{\rm lat}\le
 \frac{(s_0/8)^8}{8!\,F(0)}
 \left(P(0)+16b+c\left(v+\frac{A}{uN}\right)\right)
 =\frac{28359433838074611668103667}{1550137843705515501378437055}
 <0.018294781946800.
\]

## 6. Reproduction

Run the following from the directory of this note.

~~~sh
python -B residue_check.py
python -B residue_cross.py
~~~

The [primary check](residue_check.py) uses only standard Python 3 and the polynomial routines in [even_check.py](even_check.py). [Output](residue.log). It computes spherical coefficients with the normalized recurrence and checks nonnegative polynomial coefficients after subdivision in the Bernstein basis. On the six closed radial intervals with breakpoints $1,1+\tau,7/4,2-\tau,2,2+\tau,9/4$ use the affine piece from the interior. Both one-sided values at a jump are checked. After multiplying the comparison by $\exp(8s)$ take the Taylor sum through degree 86 with absolute error below $10^{-20}$. Multiply this error by the maximum absolute affine weight on the interval and subtract it in the test. The two rays are tested by a rational substitution as in the one-gap paper.

The [separate check](residue_cross.py) uses SymPy for the angular expansions and python-flint for exact polynomials. [Output](residue-cross.log). It forms the Laguerre polynomials by recurrence, directly brackets $\exp(-8s)$ between the odd and even Taylor sums through degrees 131 and 130, and checks both products with $P$ to handle either sign. The alternating terms decrease from index 18 throughout. For a finite interval $[l,r]$ it uses $s=l+(r-l)/(1+y)$, clears denominators and tests coefficients on the positive ray by splitting into $[0,1]$ and $[1,\infty)$ as needed.

The [search](residue_search.py) is optional. It uses the normalized Laguerre evaluator in [even_probe.py](even_probe.py), SciPy and NumPy. Its floating-point choices are separate from verification.

For example, run `OPENBLAS_NUM_THREADS=1 python -B residue_search.py trial.json`. The fitted coefficients can vary slightly with rounding. The fixed file above is authoritative for the stated bound. A repeat with the rational angular costs converted once to binary floating point gave a separately checked endpoint of 0.018294781946802.
