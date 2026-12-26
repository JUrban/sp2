# Two short gaps suffice for lattice packings in dimension 16

**Theorem.** Let $L$ be a full-rank lattice in $\mathbb R^{16}$. Suppose its nonzero squared lengths belong to
\[
  \{4,6\}\ \cup\ [8,\infty).
\]
Then its covolume is at least 16. The packing of unit balls has occupied fraction at most $\pi^8/(8!\,16)$, with equality only for the Barnes–Wall lattice up to isometry.

This is a research proof. The hypothesis only examines vectors of length less than $2\sqrt2$. Arbitrary real squared lengths above the cutoff are allowed. The unrestricted lattice problem and the unrestricted arbitrary-packing problem remain open.

There is also a version with positive tolerance, at the end of the note. For arbitrary packings with a different restriction see the [local theorem](sharp16.pdf). We use Sections 2 and 3 of that paper, which do not use the subsequent rigidity, localization or perturbation arguments.

## 1. A contact lower bound

Let $S=\{x\in L:|x|^2=4\}$ and $N=|S|$. Assume $\operatorname{cov}(L)\le16$ and only the first gap, i.e. nonzero squared lengths are 4 or at least 6. Then
\[
 N\ge4288 .
\]

Indeed the [integer coefficients](contact.json) specify a radial function $f$ using the normalized Laguerre convention of [Lemma 2 in the paper](sharp16.pdf), now with scale $s=4$ and degree 45. Explicitly
\[
 P(t)=\sum_{j=0}^{45} z_j \sum_{i=0}^j {j\choose i}\frac{(-t)^i7!}{(7+i)!},
 \qquad f(x)=e^{-2|x|^2}P(4|x|^2).
\]
Write $H$ for the same polynomial with $(-1)^j z_j$ in place of $z_j$. Its Gaussian transform is
\[
 \widehat f(y)=(\pi/2)^8 e^{-\pi^2|y|^2/2} H(\pi^2 |y|^2).
\]
The checks give $H\ge0$ on $[0,\infty)$, $P\le0$ on $[24,\infty)$, $P(16)>0$ and
\[
  \frac{\widehat f(0)}{16}>f(0)+4287 f(2).
\]
Here $f(2)$ denotes the value at radius two. Poisson summation gives
\[
 f(0)+N f(2)\ \ge\ \sum_{x\in L} f(x)
   \ \ge\ \frac{\widehat f(0)}{\operatorname{cov}(L)} .
\]
This proves the claim. The same calculation gives **mean contact count strictly greater than 4287** on any periodic packing of number density at least $1/16$ with the first gap. Indeed the dual terms there are weighted by nonnegative squared absolute values of character sums over the motif. The average need not be integral.

The arithmetic uses the integer polynomials $(8)_{45}H(t)$ and $-(8)_{45}P(24+t)$. After $t=64u/(1-u)$ and clearing the positive denominator, 94 and 73 subintervals, respectively, suffice for Bernstein positivity. The procedure is explained in the appendix of the paper. For the last strict inequality bound $\pi$ below by 3.1415926 using Machin's identity, and $e^8$ below by its Taylor sum through degree 45 after moving the exponential factor to the other side. There is also a separate Sturm check.

## 2. The angular estimate

Restore both gaps. Any two vectors of $S$ that are distinct and not opposite have inner product in $\{0,\pm1,\pm2\}$. In fact $8-2|x\cdot y|$ is the squared length of one of their sum and difference, so a value below 8 can only be 4 or 6. This is the first use of the second gap.

Write $P_j^{(n)}$ for the Gegenbauer polynomial in dimension $n$ normalized at 1. The matrix of its values on pairwise inner products of unit vectors is positive semidefinite by the spherical harmonic addition theorem. Omit the superscript for $n=16$. The exact identity
\[
 D(t)=t^2(t^2-1/16)(t^2-1/4)=
 \frac1{3072}+\frac{255}{11264}P_2(t)+\frac{85}{384}P_4(t)
       +\frac{323}{704}P_6(t)
\]
has positive coefficients. Write $a_2,a_4,a_6$ for its last three coefficients.
On $S/2$ only equal and opposite pairs give nonzero values of $D$. Thus
\[
 \sum_{x,y\in S}D(x\cdot y/4)=2ND(1)=4320N/3072 .
\]
In particular $N\le4320$. For any unit vector $e$ put $t_x=e\cdot x/2$, and write $\mathbb E$ for the uniform average over $S$. Positivity on $S/2$ together with $e$, or Cauchy–Schwarz in the harmonic feature space, gives
\[
 \sum_{j=2,4,6} a_j(\mathbb E P_j(t_x))^2 \le \frac{4320-N}{3072N}.
\]
It follows for every $u$ that
\[
 \mathbb E\, t_x^2(t_x^2-u) \ \ge\
 c_0-\sqrt{(c_2^2/a_2+c_4^2/a_4)\frac{4320-N}{3072N}}, \tag{1}
\]
where $c_0=1/96-u/16$, $c_2=(3/10-u)15/16$ and $c_4=17/24$ are the harmonic coefficients of $t^2(t^2-u)$. The right side increases with $N$.

## 3. The contacts generate the lattice

Let $L_0$ be the integer span of $S$. If it is proper in $L$, take a shortest $v\in L\setminus L_0$. Write $r=|v|^2$, which is 6 or at least 8. Every $v-w$ with $w\in L_0$ has squared length at least $r$, so
\[
  |v\cdot x|\le2,\qquad v\cdot(x+y)\le4+x\cdot y \quad(x,y\in S).
\]
Hence distinct $x,y$ in $A=\{x\in S:v\cdot x>3/2\}$ have $x\cdot y\in\{0,1,2\}$ by integrality. In (1) use $e=v/\sqrt r$.

### Case $r\ge8$

There are at most 816 points in $A$. For $x,y\in A$ the matrix with entries $(x\cdot y)(x\cdot y-1)(x\cdot y-2)$ is $24I$. The matrix of squares of the inner products is positive semidefinite. Adding three times that matrix shows that the matrix of $(x\cdot y)^3+2(x\cdot y)$ is positive definite. Its rank is at most $\binom{18}3=816$, since its features are cubic monomials together with the linear coordinates, and each linear coordinate on the sphere equals a homogeneous cubic there by $|x|^2=4$.

We have $t_x^2\le 1/8$ everywhere, and $t_x^2\le 9/128$ off $A\cup(-A)$. Thus for $u=9/128$,
\[
 \mathbb E\, t_x^2(t_x^2-u)\le
 \frac{2\cdot816}N\frac18\left(\frac18-u\right).
\]
At $N=4288$ this is strictly less than (1), and the incompatibility persists for all larger $N$.

### Case $r=6$

Here $|v-x|^2=10-2v\cdot x$ is 6 or at least 8. Hence $v\cdot x=2$ on $A$, and $|v\cdot x|\le1$ off $A\cup(-A)$. Project the points of $A$ to $v^\perp$ and normalize. The projected squared lengths before normalization are $4-4/6=10/3$. The distinct inner products after normalization are $-1/5,1/10,2/5$. Use
\[
 \frac{17}{6594}(5t-2)(5t+1)(10t-1)(495t+191)
 =1+\frac{373150}{8949}P_2^{(15)}(t)
 +\frac{10625}{471}P_3^{(15)}(t)+\frac{660000}{2983}P_4^{(15)}(t).
\]
Summing over pairs including the diagonal yields $|A|\le44982/157<287$. Now $t_x^2\le 1/6$ everywhere, and $t_x^2\le 1/24$ off $A\cup(-A)$. For $u=1/24$,
\[
 \mathbb E\,t_x^2(t_x^2-u)\le
 \frac{2\cdot286}N\frac16\left(\frac16-u\right).
\]
Again this contradicts (1) at $N=4288$ and above. Both comparisons use only rationals after squaring positive numbers. The checker verifies them and all four harmonic expansions by polynomial interpolation.

Thus $L=L_0$. Its generators have even squared lengths and integral pairings, so it is even. By the Poisson estimate in Section 2 of the [paper](sharp16.pdf) a rootless even lattice has squared covolume greater than 255. This is an integer and proves the bound.

## 4. Uniqueness for lattices

Theorem 5 in the [paper](sharp16.pdf) places any equality lattice, after a rotation and translation, in $D_{16}^+$ or in $E_8\oplus E_8$. Subtracting the image of the origin permits a linear placement. We first reduce the second option to the first.

In the second case the index is 16. Both projections are onto since each row and column has an occupied entry. Choose a nonzero additive homomorphism to $\mathbb F_2$ on the finite quotient by $L$. By unimodularity it is represented on the product by pairing modulo two with $(u,v)\in E_8\oplus E_8$. Neither component is zero modulo $2E_8$ by surjectivity of the projections. The residue space $E_8/2E_8$ has a nondegenerate pairing modulo two and a quadratic form $Q(x)=|x|^2/2\bmod 2$ polarizing to it.

The subgroup $B=\{x:(x,0)\in L\}$ in the first factor has index 16 there by surjectivity to the second factor. It contains $2E_8$ by the classification. Its image has dimension four in the residue space and contains no root class. Exactly 120 nonzero classes are represented by roots, since distinct roots coincide modulo $2E_8$ only if opposite. There are $2160$ norm-four vectors, comprising 16 signed double axes, $16\binom84$ signed four-support vectors and $8\cdot128$ half-integral vectors. They occupy classes disjoint from zero and from the roots, by the minimum length and the quadratic form. Each such class contains at most 16 norm-four vectors, by the orthoplex bound in dimension eight since differences have squared lengths at least eight. As $2160=16(256-1-120)$, every other nonzero class consists, at norm four, of eight orthogonal pairs of opposites. In particular $Q$ vanishes on the image of $B$. That image is its own orthogonal complement by dimension. Therefore the class of $u$ belongs to this image. The same argument applies to $v$.

In the orthonormal coordinates obtained by dividing the frame in the class of $u$ by two, the sublattice $\{x\in E_8:u\cdot x\in 2\mathbb Z\}$ has integral coordinates and even coordinate sum. Its covolume is two, so it is $D_8$. The other coset in $E_8$ is all half-integral since it pairs oddly with every frame vector. One coordinate sign change if necessary makes that coset $h_8+D_8$, with $h_n=(1/2,\ldots,1/2)$. Apply this in each factor. The kernel of the chosen homomorphism is now
\[
 (D_8\oplus D_8)\cup(h_{16}+D_8\oplus D_8)\subset D_{16}^+ .
\]
Thus $L$ has the required placement.

In $D_{16}^+$ the integer part of $L$ is the full lift of a linear binary code of dimension 11, consisting of even words at minimum distance four. A parity check matrix has an all-ones first row and the other four entries of its columns run over $\mathbb F_2^4$ exactly once, since repeats would give a word of weight two. This fixes the code up to coordinate permutation. The half-integral part is one translate of the integer part, by $h_{16}+w$ with $w\in D_{16}$. Changing coordinate signs in the odd positions of $w$ leaves the integer code unchanged and makes the shift $h_{16}$ modulo $2\mathbb Z^{16}$. There is thus at most one isometry class. Barnes–Wall attains equality by Section 2 of the paper.

## 5. Robustness

There exists $\delta>0$ for which the conclusion still holds for lattices of minimum squared length at least four whose squared lengths below eight are within $\delta$ of 4, 6 or 8. Otherwise take a sequence of counterexamples with $\delta\to0$, each of covolume at most 16. By Mahler compactness, after passing to a subsequence and choosing bases they converge to a full lattice. Here one may first rescale to covolume one since covolumes are bounded below by the volume of a unit ball and above by 16. Each vector in a limiting basis is tracked by fixed integer coordinates, so the exact theorem applies to the limit. It must be Barnes–Wall. Convergence of the bases gives full matches to arbitrarily small error on any fixed finite neighborhoods, uniformly over sites by lattice translations. The local volume result of Section 5 of the paper forces the bound and requires a reference in the equality case. Such a lattice is Barnes–Wall by Section 4 above, a contradiction.

## Reproduction

Run from this directory. The first two checks need no third-party software. The third uses SymPy for an independent calculation with Sturm sequences.

~~~sh
python -B certificate16.py
python -B contact_check.py
python -B contact_cross.py
~~~

[Primary log](contact.log) · [Second log](contact-cross.log) · [Search program](contact_search.py). The point of the numerical search is to obtain a short integer list. None of its floating-point choices is used in the verification.
