# Can the two-generator proof ignore all odd denominators?

December 31, 23:34 UTC. Target extends [the plane theorem](../plane.pdf). Start with an even sublattice $K$ of an even unimodular lattice in dimension sixteen. Allow at most two generators on the two-primary part of $G=K^*/K$ and **arbitrary odd part**, including arbitrary prime powers and rank. This includes $(L+\mathbb Z y)/m$ over every even unimodular $L$ when $y$ is any rational vector in $L$ coordinates and $m$ any odd integer. Goal under either common sign is mass below 15.999 in the non-half case, with the old mixed theorem for all denominators dividing twice an odd integer. Look at a packing of mass at least 15.999 with a denominator divisible by four.

## The exceptional fiber

Write $G=G_2\perp O$ for the primary split. A maximal singular subgroup has size $g=\sqrt{|G|}=q o$ with $q^2=|G_2|$ and $o^2=|O|$. Repeat the singular enlargements of K at two in the plane proof. Every step preserves the existence of an even unimodular extension by the annihilator construction there. Assume $G_2$ needs two generators (even rank). Exponent two is already settled.

Keep individual label weights $v_i=256 f_i$ giving mass $v_i/g$, with the ranks $c_i$ in the proof. A conflict has $v_i v_j\le4\cdot 2^{-c_i-c_j}$. If all ranks are positive the product bound is one as before. Unequal exponents with largest at least eight give positive ranks as before, and the sum of exponents is even. For equal exponents four, the radical shift $\kappa$ is zero, since elements of order two have half-integral Q. If any $c_i=0$, all labels at different binary residue are compatible with $i$ and those at the same residue differ by $2G_2$ on the primary part. Therefore the two-primary denominators of Q on all differences from $i$ divide four. By polarization this holds on all pairs, a settled case. This also accounts for the case where the residues do not span.

At equal exponents at least eight, all elements of order two are singular and generation at two is forced. If some $c_i=0$ we have the split plane $Q_2(a,b)=ab/q$ as in the plane proof, with $q\ge8$. Any such label has both neighboring binary residues occupied and the opposite corner missing. Thus all rank-zero labels have one common parity. Moreover the two neighboring residues determine their two primary coordinates exactly, by compatibility. Write $\alpha$ for this single value and take it as zero for the next bounds. Each label at that parity with coordinates $a,b$ has $c_i$ at least the number of its nonzero coordinates. Indeed it conflicts with the neighboring residue differing in the corresponding other parity. A rank-zero label can conflict only at that parity, so any product above one is confined to pairs with equal first or equal second coordinate.

Two weights above one in conflict require $c_i=c_j=0$, since their dimensions on the fourteen-space are at least $7+c_i,7+c_j$. Each then has weight at most two. The mass $B$ of all such offending labels is at most $6/q$. Apply the phase estimates just to that fiber. The matrix at frequency one has the odd block of norm $o$ and contributes at most $2B/q$ in mass units. At frequency one half the restricted grid is the preimage $N$ of $O$, with $N^*$ the preimage of $G_2$. Thus $N\cap N^*=K$ and $N\cap 2N^*$ has index $2^{14}$ in $K$, since the binary pairing has rank fourteen on $K$ and $[N:K]$ is odd. The norm in mass units is $2/q$. On the union of the offending labels with all labels of weight at most one, the full phase estimates give mass $A$ with $A^2\le3A+B$. Thus $A\le(3+\sqrt{12})/2$, and the heaviest even unimodular row has mass $F>12.76$.

No exterior orders four or eight modulo this row $L$ by the [coupled test](../../anchor/phase/coupled/README.md) at 12.48. Some actual order is divisible by four, thus at least twelve, since the assumed violation has a squared distance of denominator divisible by four. This test remains of order at least six for every adjacent lattice, so [the checkerboard bound](run.md) applies when changing to a checkerboard row. The [anchor theorem](../../anchor/README.md) gives $F<15.6$.
## Costs outside the row


Use the notation of the plane proof with $D$ counting exterior sites $Y$ except those of order two and integral squared norm. For each label $j$ in $Y$ sum the product estimate over incompatible labels $i$ on the heaviest row. The compatible layer has index $k=\operatorname{ord}(y+L)$ or is empty. The even part of the row is a maximal singular subgroup of $G_2$ up to translation. In the split plane it is a rectangular product of two cosets with sizes $n_1,n_2$ and $n_1 n_2=q$ by taking minima of the two valuations.

For $c_j>0$, the product bound is one apart from the one coordinate pair $\alpha$ where $c_i$ can vanish, giving at most two there. The mean over the ambient row labels is at most $9/8$. For $c_j=0$ only the same parity can conflict, and the bound there is the product of a factor two for each coordinate of $i$ agreeing with $\alpha$. Its mean is at most $(1+1/n_1)(1+1/n_2)\le15/8$ when both $n_i\ge2$. On an axis row only half share that parity and the bound is at most $1+2/q$. All these means can be multiplied by $1-1/k$ when the compatible layer is nonempty and $k$ odd, by independence from the primary coordinates. Also any conflict with nonzero primary part still has product at most one by the original split-plane proof.

For compatible layers the mass caps needed are $32/3$ at order three, $256/25$ at five, $128/15$ at six, and $9.5$ for all $k\ge7$, with $64/7$ sufficient for even $k\ge10$. See below for the checks. Thus on $Y$ we have two caps
$$
     v_j\le\frac98 M,\quad\text{or}\quad
     v_j\le\frac{15}8 M\text{ on the exceptional fiber},
\qquad
 M=\max\left(\frac1{F-9.5},\frac{2/3}{F-32/3},\frac{4/5}{F-256/25}\right).
$$

**Recover an intermediate cap.** For the label matrices at frequencies one and two, normalized by $g$ and $2g$ respectively, the operators $U$ are contractions (kernel of multiplication by two has size four). On the exceptional fiber, $\|PUP\|\le1/q\le1/8$ by the odd Fourier matrix. Consequently multiplying on each side by the square roots of the two caps has norm at most $\ell=(3/2)M$. For a contraction with $\|PUP\|\le\epsilon$ and squared caps $a\le b$, the bound is the larger root of $z^2-\epsilon(b-a)z-ab=0$. One proof is to dilate to a unitary, extending $P$ by zero. The projections $P,U^*PU$ have product norm at most $\epsilon$. The norm comparison follows by diagonalizing the sum of two weighted projections, or direct Cauchy. Substitute $a=9/8,b=15/8,\epsilon=1/8$ to get exactly $3/2$.

Let $T=|\sin\theta|$, $\theta=\pi Q(x-y)$. With $r=9/10$, $a=(3r^2-1)/(2r^3)$ and $b=1/(8r^3)$ one has
$$
                  T\ge a T^2+b\sin^2(2\theta),
$$
by tangency, equivalently $T(T-r)^2(T+2r)\ge0$. Use the two operator estimates on the right, with real parts $\cos2\theta$ and $\cos4\theta$. Compress the sine matrix on both row and $Y$, as before. If every point of $Y$ has incident sine cost on the row at least $s$ then
$$
             D\le\frac{2+(a+2b)\ell}{a+b+2s^2/F}.
$$
The second harmonic matters especially on the lowest masses.
### Details and checks to make

For the contraction claim one can avoid dilation. Normalize away $M$, put $A=aI+(b-a)P$ with $a=9/8,b=15/8$. The desired inequality is $U^*AU\le(9/4) A^{-1}$. It follows from
$$
          U^* P U+(16/15) P\le(7/6)I,
$$
by $U^*U\le I$. Stack $PU,\sqrt{16/15}P$ and multiply by the adjoint on the right. The diagonal block norms are at most $1,16/15$ and the cross norm at most $\sqrt{16/15}/8$. This scalar two by two matrix has largest eigenvalue $7/6$.

For the compatible layer at order three use the third-order root count in [roots](../../oddorder/roots.pdf), last part of the price lemma. The cases $512p=162,270$ give mass below eight even with $F\ge12.76$, and 324 gives $32/3$. For the others use root cliques. In $D_{16}^+$ a coordinate group with equal residues of $y$ up to sign gives a clique its size by unit vector differences. There are at most $\lfloor k/2\rfloor+1$ possible residues up to sign. At six if $6y$ has half-integral coordinates there are only three. With integral coordinates the only way to avoid a clique of five is four each with absolute residues $0,1,2,3$ modulo six. This gives squared norm $56$ modulo twelve, impossible for a compatible layer. In $E_8$ use the extended simple diagram deletion in [planes](../../mixed/planes/planes.pdf). To get below five at six one must delete nodes 1 and 6, spending all six. This gives the representative $(0,0,0,0,1,1,1,5)$ for $6y_i$ of half squared norm 14. Both factors cannot do this as $6\mid Q(6y)$. Check all clique counts and thresholds up to 27, above which $256/k\le64/7$.

Use for $Y$ the prices
$$
 s\ge\max(3.77-\delta,4.77-1.5\delta)\quad (F\le14.9),
 \qquad s\ge\frac12\left(F-\frac{\delta}{1-11.4\delta/F}\right)\quad (F\ge14.8).
$$
Take the better in the overlap. For the first use $\tau=1,3/2$ in [roots](../../oddorder/roots.pdf). Check equally spaced $k=5,7,9,\ldots,14$ and the 36 interval lower integral, giving all $k\ge15$. At six if there is no compatible layer take shifts $1/6,1/3,1/2$ up to reversal. With a compatible layer use $(F-128/15)/2$. At three use $(\sqrt3/2)(F-32/3)$ with a compatible layer or $F/3$ without. Order two in $Y$ always costs $F/\sqrt2$.

For the second use the multiplier of the plane proof with the weights from [the price note](../../oddorder/price.md). At $t_r=1/2$ unpaired mass is at least $F-64/7$ from the compatible caps (only even order matters). Give these steps weight $F/(F-64/7)<2.62$. For $0<t_r<1/2$ give weight $\sin^2(\pi t_r)(1+\lfloor 1/(2t_r)\rfloor)$, at zero weight zero. This is at most 1 up to $1/6$, 1.5 up to $1/4$, two otherwise. The total on any dependent triangle with no half is at most five, as in the note. With one half the other two sum to at most half, so their weights sum to at most three. For the smaller $t$ in $(1/6,1/4]$ and larger above $1/4$ use $3\sin^2(\pi t)+2\cos^2(\pi t)$. With two halves the third term vanishes. Hence a triangle costs at most 5.7, and all other components cost at most $2(2.62)$ per unit of deficit. This gives the stated multiplier.

The exterior order-two integral mass $B$ uses Section 7 of the plane proof, since all the conflicts used have nonzero primary part. The checkerboard step is now [uniform](run.md). Put $t=(F-40/3)_+$ and $e=(\sqrt{1+t^2}-t)/2$. Up to $128/9$ take
$$
               B\le e+1/(2(F-32/3))+\mathbf 1_{F\le40/3}/F.
$$
Indeed when $F>40/3$ both choices on one direction are impossible. Add the two crossing inequalities in one nonzero projection to get $(1+p/2)F\le16$ with $p\ge7/16$. For $128/9<F\le512/35$ take
$$
        B\le\max(e,\min(2e,1/(2w))),\qquad w=F-64/7-2\delta
$$
with no reciprocal term at $w\le0$. When both directions occur each odd mass is at least $w$ by the joint clique and the other odd mass at most $2\delta$. Through $136/9$ thereafter take $e$, then zero. These upper bounds decrease. Check $F+D+B<15.999$ by rational intervals. Current sampled minimum slack against 16 is about 0.006 at 14.865. Need audit and independent exact checks.
