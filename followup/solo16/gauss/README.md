# A determinant gap for even lattices in dimension 16

**Update.** The [mixed Gauss test](mixed/README.md) extends the gap to the exact second determinant, 512. The binary argument below retains a shorter proof of a weaker result.

**Theorem.** Let $L$ be an even integral lattice of rank 16 with no roots, where a root is a vector of squared length two. Write $d$ for the determinant of its Gram matrix, so its covolume is $\sqrt d$. Either $L$ is isometric to Barnes–Wall at minimum squared norm four and $d=256$, or
\[
                             d\ge404 .
\]
This theorem is about **even integral lattices**. General real lattices can have determinants arbitrarily close to 256 from above by rescaling. The proof here uses only the last, elementary even-lattice portion of [the lattice paper](../lattice/lattice.pdf), the Gaussian tests in this directory and the argument below.

## 1. Modulo two

For any even lattice $M$ of rank 16 put $V=M/2M$. Write $q(x)=|x|^2/2\bmod 2$ and $\epsilon(x)=(-1)^{q(x)}$. The polar form of $q$ is the pairing modulo two. Denote its radical by $R$ and put $r=\dim R$. The integer $r$ is even, by alternation, and $2^r$ divides the Gram determinant, by reducing a Gram matrix modulo two. For $y\in M^*$ let
\[
 \rho(y)=2^{-16}\sum_{x\in V}\epsilon(x)(-1)^{x\cdot y}.
\]
Squaring this sum and collecting pairs with fixed difference $v$ gives
\[
 \rho(y)^2=2^{-16}\sum_{v\in R}(-1)^{q(v)+v\cdot y}.
\]
Only $v$ in $R$ contribute because the sum of any nontrivial character vanishes. In particular $|\rho(y)|\le 2^{-8+r/2}$ and $\rho(0)>0$ requires $q$ to vanish on $R$.

Use the Fourier transform with kernel $e^{-2\pi i x\cdot y}$. For a radial Schwartz function $F$ and $D=\operatorname{covol}(M)$, summing Poisson on the cosets of $2M$ gives
\[
 D\sum_{x\in M}\epsilon(x)F(x)=\sum_{y\in M^*}\rho(y)\widehat F(y/2),
 \qquad D\sum_{x\in M} F(2x)=2^{-16}\sum_{y\in M^*}\widehat F(y/2).
\]
Choose $K\ge 2^{8+r/2}$, and $a=0$ or $1$, allowing $1$ only if $\rho(0)\le0$. If both $\widehat F$ and $\widehat G$ are nonnegative then
\[
 D\sum_{x\in M}\left(G(x)+F(2x)-\epsilon(x)F(x)/K\right)
 \ \ge\ \widehat G(0)+a\,2^{-16}\widehat F(0).
\]
Indeed $2^{-16}-\rho(y)/K\ge0$, with the improved estimate at zero. Write $H[m]$ for the expression in parentheses at $|x|^2=2m$. If $H[m]\le0$ for every integer $m\ge2$ and $M$ has at most $b$ roots, then
\[
 D\big(H[0]+b\max(0,H[1])\big)\ \ge\ \widehat G(0)+a\,2^{-16}\widehat F(0).
 \tag{1}
\]

The following are strict lower bounds on $D^2$ from (1). Section 5 gives the check. A zero in the roots column requires a rootless lattice.

| File | Maximum $r$ | $K$ | $a$ | Roots $b$ | $D^2$ exceeds |
| --- | ---: | ---: | ---: | ---: | ---: |
| [r0](r0.json) | 0 | 256 | 0 | 0 | 426 |
| [r2](r2.json) | 2 | 512 | 0 | 0 | 380 |
| [r2z](r2z.json) | 2 | 512 | 1 | 0 | 409 |
| [r2m](r2m.json) | 2 | 512 | 0 | 24 | 100 |
| [r4m](r4m.json) | 4 | 1024 | 0 | 24 | 92 |
| [r4zm](r4zm.json) | 4 | 1024 | 1 | 24 | 104 |

## 2. A congruence

For an even Gram matrix $A$ of order 16 work modulo 16. An invertible change of basis over this ring splits it as
\[
               U\perp 2B
\]
where $U$ is even and nonsingular modulo two of order $16-r$, and $B$ has order $r$. To see this, as long as an odd pairing occurs, split off the even binary block containing it. The off-diagonal entry is odd, so the determinant of that block is a unit and one can clear all its cross terms. Equivalently one can do this over the rationals with odd denominators, which permits division of the determinant by $2^r$ before reduction. All changes of basis multiply the determinant by an odd square, hence preserve its odd-denominator value modulo eight after that division. The last $r$ basis vectors span $R$ modulo two. If $q$ vanishes on $R$ then $B$ has even diagonal.

An even binary block with diagonal $2h,2j$ and odd off-diagonal entry has determinant $4hj-1\bmod 8$, and the sum of $(-1)^q$ over its four binary vectors is $2(-1)^{hj}$. Thus an even matrix of even order $n$ has determinant $(-1)^{n/2}\bmod4$ when nonsingular modulo two. If singular, its determinant is divisible by four by alternation. In particular
\[
 \rho(0)>0 \quad\Longrightarrow\quad
 \frac{\det A}{2^r}\equiv 0\text{ or }1\pmod4.                     \tag{2}
\]
Indeed the two even matrices $U,B$ have orders summing to 16. Also, when $\rho(0)>0$, multiplying the binary block sums shows that an even number of the blocks of $U$ have $hj$ odd. Then $\det U\equiv(-1)^{(16-r)/2}\bmod8$.

## 3. Finding an even extension

For rootless $L$, the one-function bound of [Section 9 of the lattice paper](../lattice/lattice.pdf) gives $d>255$ and identifies the case $d=256$ without assuming perfection. Suppose $256<d<404$. Apply Sections 1 and 2 to $L$. The first row excludes $r=0$.

For $r\ge4$, the subgroup of order dividing two in $L^*/L$ is $R/2$ in the sense that it consists precisely of the classes $x/2+L$ with $x\bmod 2L\in R$. Its dimension is $r$. Squared length modulo one is additive there and takes values in $\{0,1/2\}$, so the kernel has dimension at least three. On this kernel squared length modulo two is a quadratic form over $\mathbb F_2$, with polar pairing twice the inner product. It has a nonzero zero, since otherwise a fixed basis vector would pair to one with each of two other basis vectors and also with their sum. Adjoining this class gives an even index-two extension.

If $r=2$, the second and third rows give $d>380$ and $\rho(0)>0$. Now $d/4$ is one of $96,97,98,99,100$. Congruence (2) leaves $96,97,100$. We seek a nonzero binary vector $v$ in the last two coordinates with $v^tBv\equiv0\bmod4$, so that its lift $x$ has $|x|^2\equiv0\bmod8$. This allows adjoining $x/2$. Lifts of the chosen ring basis can always be taken integral modulo 16. If $d/4$ is even, $B$ is singular and alternating modulo two of order two, so all its entries are even. Then $v^tBv/2\bmod2$ is linear and has a nonzero zero. If $d/4=97$, the stronger congruence for $U$ gives $\det U\equiv-1\bmod8$. Thus $\det B\equiv-1\bmod8$, so one of its two diagonal entries is divisible by four by the binary formula. Again the extension exists.

## 4. Counting roots in the extension

Write $M$ for the resulting even lattice and $d'=d/4$ for its determinant. Thus $64<d'\le100$. Its radical dimension $r'$ is at most four, since the interval contains no multiple of 64. Every root belongs to the single coset $M\setminus L$. Two distinct root lines are orthogonal, since both the sum and the difference of representatives are nonzero in $L$ and have squared length at least four.

Let the $n$ root lines span a subspace $W$. Their integral span $T$ has Gram matrix $2I_n$. Put $S=M\cap W$. Since $T\subset S\subset T^*$, the quotient $S/T$ is a binary code of dimension $k$. Each word has weight divisible by four by evenness, and a word of weight four would give a further root, by taking the half-sum of its indicated roots. Thus all nonzero weights are at least eight. The group $S^*/S$ has order $2^{n-2k}$ and exponent dividing two, since $2S^*\subset 2T^*=T$. The Gram matrix of $S$ therefore has rank $2k$ over $\mathbb F_2$, by Smith normal form. Since $S$ is primitive, its basis extends to $M$, whose binary Gram rank is at most $2k+2(16-n)$. Hence
\[
                       k\ge n-8-r'/2\ge n-10 .
\]
If $13\le n\le16$, then $k\ge3$. Summing codeword weights gives $8(2^k-1)\le n\,2^{k-1}$, since each coordinate is nonzero on at most half the words. For $n=13$ this is impossible at $k\ge3$. For $n=14$ it is impossible at $k\ge4$. For $n=15$ it is impossible at $k\ge5$. If $n=16$ then $M=S$ gives $d'=2^{16-2k}\le16$, again impossible.

Consequently $M$ has at most 24 roots. Row four excludes $r'\le2$. Now $r'=4$ gives $16\mid d'$, hence $d'=80$ or $96$. Row five excludes 80. For 96 we have $d'/16=6$, so (2) forces $\rho_M(0)\le0$, and row six excludes 96. This proves the theorem.
## 5. Arithmetic and reproduction

Use the [Laguerre polynomials of index seven](../even.md), normalized by $B_j(0)=1$. For a list $z$ put $P_z=\sum z_jB_j$ and $Q_z=\sum(-1)^j z_jB_j$. Take $s=3$. The list $z$ specifies $G$ and $w$ specifies $F$ via
\[
 G(x)=e^{-s|x|^2/2}P_z(s|x|^2),\qquad
 \widehat G(y)=(2\pi/s)^8 e^{-2\pi^2|y|^2/s}Q_z(4\pi^2|y|^2/s).
\]
The usual generating function and Gaussian transform give the formula. Thus the frequency checks are two polynomial inequalities on a ray. With $X=2ms$,
\[
 K e^{ms}H[m]=K P_z(X)-(-1)^m P_w(X)+K e^{-3ms}P_w(4X).
\]

From this directory run the following. Both implementations take an optional list of certificate filenames, or by default check every binary test here. The first uses only standard Python. The second uses python-flint. Run the separate even-lattice check as well.

~~~sh
python -B ../even_check.py
python -B ../even_cross.py
python -B check.py
python -B crosscheck.py
~~~

[The primary check](check.py) uses the explicit binomial expansion and Bernstein subdivision from the even check. It evaluates shells through $m=255$ with directed integer bounds from the degree 99 and 100 Taylor polynomials for $e^{-9}$ and then checks Taylor coefficient signs of $KP_z\pm P_w$ from 1536 and $P_w$ from 6144. For the root estimate it also uses the degree 59 lower Taylor sum for $e^3$. Machin's identity supplies the lower bound on $\pi$. [The second check](crosscheck.py) constructs all polynomials by recurrence, uses Sturm sequences on the rays, and Arb enclosures for the finite shells, constants and ratios. It switches to continuous tails at $m=170$. The two calculations share only the data and mathematical argument. The outputs are in [check.log](check.log), [roots.log](roots.log), [crosscheck.log](crosscheck.log) and [roots-cross.log](roots-cross.log).

For the floating search use NumPy and SciPy in addition to the parent directory. The following example searches for the last row. Set ROOTS=0 for rootless tests, ZERO=0 for $a=0$, and replace 1024 with the appropriate $K$. All tests use degree 57 except r6 at degree 63. The exact verifiers are required after any new search.

~~~sh
PYTHONPATH=.. MARG=2e-6 IT=22 ROOTS=24 ZERO=0.00390625 python -B search.py 57 3 1024 trial
python -B export.py trial.npz trial.json
python -B check.py trial.json
python -B crosscheck.py trial.json
~~~
