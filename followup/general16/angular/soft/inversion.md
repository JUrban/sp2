# Inverting the first annulus

Let $p$ be any packing center and let $P$ consist of displacements to other sites with squared lengths $s\in[4,6]$. Use the coordinates
\[
            x=2v/|v|^2,\qquad q_x=|x|^2=4/s,\qquad d_x=1-q_x .
\]
Then $2/3\le q_x\le1$ and the exact pair condition is
\[
                  2x\cdot y \le 1-d_xd_y .
\]
Indeed $v=2x/q_x$, so the inequality before simplification is $q_x+q_y-2x\cdot y\ge q_x q_y$. In particular the ordinary triple domain for a kissing configuration is retained. The Gram matrix of an inverted triple, with the three diagonal entries increased to one, is positive semidefinite. We prove that the local allowances used in the [6999 argument](../record/README.md) extend too, most of them unchanged. Positivity of the angular kernels **does** need modification. Substituting these products into ordinary spherical harmonics is generally invalid.

## Bisectors, rank, integer charges and tilts

Fix two distinct points $x,y$ of the inverted annulus. Write $t=x\cdot y$, $u=x\cdot z$, $v=y\cdot z$ and $s=u+v$ for each remaining point $z$. For real $a,b$ put
$L=(a^2+b^2)/2+abt$. Then
\[
 \sum_z ((au+bv)_+^2-L)_+ \le L .
\]
For $k$ positive summands let $h_z=au+bv$ on this set and $H=\sum h_z^2$. Then
\[
 H^2\le\|a x+b y\|^2\left\|\sum h_z z\right\|^2
       \le 2L \cdot (k+1)H/2
\]
by the norm and product bounds. This proves the claimed inequality, including empty sums. It applies to both signs of both ordinary bisectors and to all the tilted prices. For the positive sum put $L=1+t$. Since $s\le1$, we also have, for any integer $r\ge1$,
\[
 \sum_z ((r+1)s_+^2-(r+2)L)_+
           \le r((r+1)-(r+2)L)_+ .
\]
Indeed each positive charge needs more than $L/(r+1)$ in the first estimate, allowing at most $r$ such charges.

The [rank saving](../record/rank.md) holds on $-1\le t\le0$,
\[
 \sum_z (s_+^2-L)_+\le \min(L,-15t).
\]
Only $-1/16<t<0$ needs work. The positive contributors have strictly negative mutual products after orthogonal projection away from $x+y$. Thus there are at most sixteen. If sixteen contribute, project away from both $x,y$, which are independent in this range. Some pair has nonnegative residual product in dimension fourteen, by the affine dependence argument. Let their columns of products be $h,h'$ with entries $u,v$. These are positive as $s>\sqrt L$ and neither product exceeds $1/2$. For the Gram matrix $B$ of $x,y$ and the corresponding matrix $B_0$ with unit diagonal, $B^{-1}\ge B_0^{-1}$ entrywise since $t\le0$. Thus the pair has
\[
 \tfrac12\ge h^\top B^{-1}h'\ge h^\top B_0^{-1}h'
       = \frac{ss'}{2L}+\frac{(u-v)(u'-v')}{2(2-L)}.
\]
Write $w=\sqrt L$. As $|u-v|\le1-s$, this implies
$w(s+s'-2w)\le ss'-L\le L(1-w)^2/(2-L)$.
Their two charges sum to at most
$(1+w)(s+s'-2w)\le(1-L)w(1-w)/(2-L)\le1-L$.
Each other term is at most $1-L$, proving the saving.

The [adaptive negative-edge hinges](../record/kr/upper_bounds/neighbors.py) on the mesh of denominator 128 work unchanged. In a hat with upper $1+t\le L_*$ and slope $e$, the $k$ positive charges $(1+e(s-1))_+$ have sum at most
\[
                 \min(k, k-e(k-\sqrt{L_* k(k+1)})).
\]
Indeed $\sum s\le \|x+y\|\|\sum z\|\le\sqrt{L_* k(k+1)}$. If the target $j=\min(16,\lfloor L_* /(1-L_*)\rfloor)$ is below sixteen, the slope from the code ensures the second expression is at most $j$ at $k=j+1$. The expression is concave in $k>0$ and at least $j$ at $k=j$ since $j\le L_* /(1-L_*)$ (use the continuous value at zero). If $j=16$, $1-1/e\ge\sqrt{L_*}$ and strict obtuseness after projection away from the sum gives the result.

## The common-neighbor cubic

Use the mesh and constants of [common.py](../record/kr/upper_bounds/common.py). Suppose
\[
 t\in[a,b]=[(i-1)/64,(i+1)/64],\quad
 -30\le i\le22,\qquad e\in\{16,64,256\},\quad c=1-1/e.
\]
Set
\[
 P=\frac{c^2}{2(1+b)},\quad D=\frac{(1-c)^2}{2(1-b)},\qquad
 M=\tfrac12-P+D,\qquad L=1-\frac{1}{2(1+a)}-D.
\]
The following bound holds.

* If $M<0$, the original charge $(1+e(s-1))_+$ has sum at most
$\min(15,\lfloor1-(1-P)/M\rfloor)$.
* If $M\ge0$, $L>1/3$ and $Q=M/L<1/\sqrt{14}$, put
$\theta=2(1+b)Q/c$ and use the charge
\[
                 (1+e(s-1-\theta d_z))_+ .
\]
Its sum is at most the original cubic integer
\[
  \left\lfloor
     \frac{(1-Q)(1+p)^2}{(2p-Q)/14-Qp^2}
  \right\rfloor,\qquad p=\frac{1+Q}{1+14Q}.
\]

Any of the nonnegative charges in this note may also be multiplied by arbitrary individual weights in $[0,1]$. When using a trivial allowance for a sum over other points, replace the count of other points by their total weight.

### Proof

Fix two positive contributors, with product columns $h,h'$. Their entries lie between $7/16$ and $1/2$. Write $B,B_0$ as above. The matrix $B$ is positive definite since $|t|\le31/64<2/3$. For $M<0$ we have $t<0$, so $h^\top B^{-1}h'\ge h^\top B_0^{-1}h'\ge P-D$ as before, using $|u-v|\le1-c$. The squared residual norms are at most $1-P$ by projection onto $x+y$. Strict obtuseness and the squared sum in dimension fourteen give both stated bounds.

For $M\ge0$ write $A=h^\top B^{-1}h'$, $T=h^\top B^{-1}h$ and $T'=h'^\top B^{-1}h'$. If the residual product is nonpositive the desired product bound with cutoff $Q$ holds directly, provided the residuals are nonzero. We address zeros below. Suppose the residual product is positive. We claim its normalized value cannot cross the cutoff downwards as the two diagonal entries of $B$ are raised to one, without changing any other product or squared norm. Along this path $B$ remains positive definite, and all Gram conditions persist.
The two entries of $B^{-1}h$ and of $B^{-1}h'$ are positive by the inverse formula. Indeed for nonnegative $t$ one has $t/q_y\le69/128$, and $(7/16)-(1/2)(69/128)>0$. Each entrywise ratio between corresponding vectors in either order is less than $8/5$. For nonpositive $t$ the ratio is at most $8/7$. For nonnegative $t$ it suffices to check
\[
         \frac{1/2-(7/16)(69/128)}{7/16-(1/2)(69/128)}
                     <\frac85 .
\]
Thus $A$ decreases, the residual product stays positive, and
$T\le(8/7)A<4/7$ by comparing $h,h'$ directly against $B^{-1}h$. The same holds for $T'$. The squared residual norms $l=q_z-T$, $l'=q_{z'}-T'$ exceed $2/21$.

Write $\gamma$ for the current normalized residual product. Its derivative in a diagonal entry $j$ of $B$ is
\[
      \alpha\beta-\gamma(\alpha^2+\beta^2)/2,
      \qquad
      \alpha=(B^{-1}h)_j/\sqrt l,\quad
      \beta=(B^{-1}h')_j/\sqrt{l'}.
\]
The ratio between $\alpha,\beta$ in either order is below $(8/5)\sqrt{21/2}<6$. Thus on $0\le\gamma\le Q<1/\sqrt{14}$ the derivative is positive by $2/(6+1/6)>1/\sqrt{14}$. It follows that if the terminal value is at most $Q$, so is the initial one. More precisely only monotonicity below the cutoff is asserted or needed.

At $B_0$ the squared residual norms are at least $L-d_z,L-d_{z'}$, respectively. The residual product is at most
\[
 M-\frac{c\theta(d_z+d_{z'})}{2(1+b)}
     =Q(L-d_z-d_{z'})\le Q\sqrt{(L-d_z)(L-d_{z'})}.
\]
This follows from the strict lower bounds on $s,s'$ at positive charges. Finally if one initial residual is zero and there is a second contributor, then $A\le1/2$ and the same comparison $T\le(8/7)A\le4/7$ is impossible for a zero residual. Hence we have either a singleton or unit vectors in dimension fourteen with cutoff $Q$. Applying the normalized Gegenbauer expansion of $(X-Q)(X+p)^2$ gives the stated integer upper bound, since the nonconstant coefficients are nonnegative and the constant is $(2p-Q)/14-Qp^2>0$. This proves both cases.
