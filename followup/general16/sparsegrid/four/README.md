# The exact two-point Fourier limit for the period group $4G$

[Verifier](check.py) · [Output](check.log) · [Sharp bound with $2L$ periods](../torus.pdf)

Let $L$ be the Barnes–Wall lattice of minimum length two, $G=L^*$ and $A=G/4G$. An independent set is a subset of $A$ containing no difference in $S_2\cup S_3$, where $S_j$ consists of classes represented by vectors of squared length $j$. These are exactly the admissible choices of sites for a packing of separation two on $G$ with periods $4G$. This period cell is 256 times as large as for the earlier proof. The group has order $2^{32}$, and $L/4G$ occupies $2^{24}$ sites.

## Result

**Theorem, computer-assisted.** Among all real functions $f$ on $A$ with $f(0)=1$, nonnegative Fourier transform and $f\le0$ away from $\{0\}\cup S_2\cup S_3$, the maximum of $\widehat f(0)$ is
\[
             r=\frac{140288}{623} \simeq 225.1813804.
\]
There are no symmetry assumptions on $f$. Consequently the two-point linear program gives an upper bound $2^{32}/r=(623/548)2^{24}$ on the size of an independent set. This leaves an excess of more than 13 percent. Whether $2^{24}$ is the true maximum is unresolved here.

**Corollary.** For any absolutely summable function $F$ on the infinite grid $G$ with $F(0)=1$, nonnegative Fourier transform and $F(v)\le0$ for $|v|\ge2$, one has $\sum_v F(v)\le r$. Indeed, periodize $F$ modulo $4G$. The resulting function satisfies the sign tests since each Fourier coefficient is a value of the original transform, and its origin value is at most one since $4G$ has minimum length $4\sqrt2$. If this origin value vanishes, Fourier inversion gives the zero function. Otherwise normalize it to one. The same proof applies to finite quotients with period subgroup contained in $4G$.

## Certificates

The Fourier transform here uses a sum with characters, with no division by group order, in both directions. For any feasible $f$ and any independent set $B$, the quadratic form $\sum_{u,v\in B} f(u-v)$ is at most $|B|$ and at least $\widehat f(0)|B|^2/|A|$. The following function attains the claimed Fourier objective.
\[
     2551808 f=2551808\,1_0+69504\,1_{S_2}+7124\,1_{S_3}-75\,1_{S_5}.
\]
The three shell sizes are $4320,61440,2211840$ respectively. Short representatives are unique since $2\sqrt5<4\sqrt2$. The transform is nonnegative by the first check below.

For the other direction, take a **nonnegative** function $g$ on the character group with $g(0)=1$, $\widehat g\ge0$, vanishing transform on $S_2\cup S_3$ and $\widehat g(0)=r$. Then any feasible $h$ satisfies
\[
      \widehat h(0)\le \sum_y g(y)\widehat h(y)
           =\sum_x h(x)\widehat g(x)\le r .
\]
To specify $g$, choose any basis for $G$ and write $x,y$ as row vectors modulo four with character $\mathrm i^{xy^\top}$. The first two directions of the proof use the same basis. For a character $y$, let $b(y)$ be the orbit size of $y\bmod2$ under the five generators on the dual group described below. Take $g$ zero except at zero and the zeros of $\widehat f$. Its values there are given by the table. The transform checks verify this formula suffices.

| Class | Number of characters | $174440g$ |
|---|---:|---:|
| Origin | 1 | 174440 |
| $\widehat f=0,\ b(y)=1$ | 135 | 10920 |
| $\widehat f=0,\ b(y)=32400$ | 4147200 | 7 |
| $\widehat f=0,\ b(y)=120$ | 1720320 | 5 |

## Exact verification

Run `python -B check.py` here with NumPy and SymPy. The calculation took about 15 seconds and less than 400 MiB in development. It uses no numerical optimizer.

1. For the grid model see [the first paper](../torus.pdf). Rows of $B$ form a basis for $G$, computed by Hermite reduction using generators in $G$ and checked by the covolume. For squared lengths 2, 3 and 5, integer vectors contribute only the signed pairs for 2. Vectors with sixteen half-integer coordinates have squared lengths in $4+2\mathbb Z_{\ge0}$. For the others choose the eight half-integer positions on an affine hyperplane. The baseline cost is two. For 3 add one signed unit outside. For 5 add either three signed units outside or one signed unit outside and an increase of a half-integer magnitude from $1/2$ to $3/2$. Only choices of even coordinate sum are kept.
2. Use five orthogonal matrices on the physical space. They permute labels by translation by the first unit, cyclic permutation of the bits and a transvection, change signs where the two lowest bits are both one, or apply the orthogonal binary Walsh matrix on the two lowest bits separately for each pair of upper bits. Each matrix $U$ is checked by exact arithmetic for orthogonality and integrality of $M=BUB^{-1}$ and $M^{-1}$. On rows of the two groups the actions are $M$ and $M^{-\top}$. The tests $f$ and $g$ are invariant under these paired actions by definition. It suffices to find the orbits modulo two. For each orbit, breadth first traversal also records matrices $T_v$ modulo four taking its low representative to the low word $v$ after reduction modulo two. In each direction there are six orbits on the 65536 low words. All high words are tested for each low representative.
3. For each low dual representative $b$ compute the first transform simultaneously at $b+2z$ for binary $z$. Group the contributions $f(x)\,\mathrm i^{xb^\top}$ according to $x\bmod2$ and apply the binary Walsh transform. This gives exactly the desired sums since the remaining factor is $(-1)^{xz^\top}$. The real and imaginary parts are handled separately. The transformed values identify the support of $g$ over the low word $b$. Write $Z$ for the binary indicator of these zeros indexed by $z$.
4. For the reverse test, take a primal low representative $a$. The dual points over $v$ in the orbit of $b$ arise as $(b+2z)T_v$. Their contribution from the zeros to the reverse transform at $a+2w$, up to the constant in the table, is
\[
       (-1)^{vw^\top}\,\mathrm i^{bT_v a^\top}
                    \sum_z Z(z)(-1)^{zT_v a^\top}.
\]
The inner sum uses one binary Walsh transform shared among all $v$. Another Walsh transform gives the outer sums for every $w$, including the separate origin contribution. We also take every short vector of the three shells back to the computed fibers using inverses of the recorded matrices. We check the reverse transform vanishes at all those vectors.
5. The scaled tests have sums of absolute values $906395648$ and $39280640$. All partial transform sums have these bounds or smaller, and signed 64-bit arithmetic suffices. Products used for coordinate conversions are in 32 bits. The basis conversion matrix $2B^{-1}$ has entries checked below 1000 in absolute value, and all orbit products are reduced modulo four at each step. The largest binary word index is 65535.

The numerical search used a finer orbit decomposition. No identification of orbits modulo four or of the full automorphism group enters either proof.
