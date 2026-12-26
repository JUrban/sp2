# A local distance condition giving the exact Barnes–Wall bound

**Theorem.** A packing of unit balls in 16-space has upper occupied volume fraction at most $\pi^8/(8!\,16)$ if every pair of centers at distance at most **4000** has even integral squared distance. Barnes–Wall attains the bound. There are no conditions on the distances of more widely separated pairs.

The radius 4000 is a sufficient constant. Its size comes from a general way of combining local bounds, and we have made no attempt here to minimize it. We use the [even-spectrum proof](even.md), including its degree-57 polynomial. The additional inequalities on constants have a [short rational check](localize.py).

The difficulty in localizing the result is that two patches can generate different lattices. Simply bounding each patch with a boundary allowance gives a fixed error in the density. We prove that a suitable local average can vary from patch to patch while still giving the exact global bound. The proof uses commuting convolutions and integration by parts. It does not match lattice coordinates across patches.

## 1. Local averaging kernels

Write $\mu$ for the counting measure of the centers. For any ball of radius 2000, subtract an origin in the patch. The integer span $L$ of the resulting sites has integral inner products and even squared norms by polarization. In its own span it is discrete as in the [global proof](even.md). Use the zero lattice for an empty patch.

Starting with the zero subspace, adjoin independent vectors of $L$ whose distances to the preceding subspace are at most $9/2$, until this is impossible. Let $U$ be the resulting space, $r=\dim U$, $q=16-r$ and $L_0=L\cap U$. Two different parallel slices of the patch in the direction $U$ have perpendicular separation greater than $9/2$. Within each slice the sites belong to one translate of $L_0$. The Voronoi domain $V$ of $L_0$ in $U$ has radius at most $(9/4)\sqrt r$. Indeed, rounding in reverse order along the orthogonalized chosen vectors makes each orthogonal component of the error at most $9/4$. The domain has volume $d_0=\operatorname{covol}(L_0)$.

Apply the global lattice inequality to $L_0\oplus 2\mathbb Z^q$ in orthogonal coordinates. Its roots are the $R$ squared-norm-two vectors of $L_0$. Take $c=32$ if there are 16 orthogonal roots, $c=30$ otherwise. Section 2 of the global proof gives
\[
  2^q d_0(1+R/c)\ge16.
\]
Let $K$ be the convolution of three probability measures.

1. Give mass $c/(c+R)$ to 0 and $1/(c+R)$ to each root.
2. Take uniform volume on $V$.
3. Take uniform volume on the radius-$9/4$ ball in $U^\perp$.

Use point masses for zero-dimensional factors. The transverse ball has volume at least $2^q$ for all $0\le q\le16$, by the unit ball recurrence $v_j=(2\pi/j)v_{j-2}$. The kernel has radius at most $\sqrt{(9\sqrt r/4)^2+(9/4)^2}+\sqrt2<11$. If $\mu_0$ is counting measure in this patch, then
\[
 K*\mu_0\le\frac{c}{(c+R)d_0\,2^q}\le\frac1{16}
 \quad\text{almost everywhere}.
\]
Indeed, at most one slice contributes. In that slice each lattice site receives weight at most $c/(c+R)$ from the first convolution, by the orthogonal-axis argument in the global proof. Its Voronoi tiles have disjoint interiors.

## 2. A lemma on local averages

We state the lemma in dimension $n=16$, in units where the kernel radius is at most 1. Work on a flat cubical torus of side greater than 1000 with its unnormalized volume element. Let $f$ be a smooth real function. Suppose that at every $s$ there is a probability measure $K_s$ supported in the unit ball about **zero**, with
\[
 g_s(x)=(K_s*f)(x)\ge0 \qquad (|x-s|\le179).
 \tag{3}
\]
Assume the family is measurable in $s$. Then $\int f\ge0$.

### A smooth partition and a comparison

Put $T=160$ and let $w$ be $(T-|x|)_+$, normalized to integral one and then convolved with a smooth probability bump of radius less than $1/4$. Write $w_s(x)=w(x-s)$, so $\int w_s(x)\,ds=1$. Put
\[
 M=\iint w_s(x)g_s(x)\,dx\,ds\ge0 .
\]
For a nonnegative function $a$ write $a^{+b}(x)=\sup_{|z|\le b}a(x+z)$ and $a^{-b}(x)=\inf_{|z|\le b}a(x+z)$. The following bounds hold for $0\le b\le18$.
\[
 \|w^{+b}\|_1\le(1+b/T)^{n+1},\quad
 \big\||\nabla w|^{+b}\big\|_1\le\frac{n+1}{T}(1+b/T)^n,\quad
 m:=\int w^{-2}\ge(1-2/T)^{n+1}.                         \tag{4}
\]
For the tent before smoothing compare to tents of radii $T\pm b$ with the original normalization. Bound its gradient by the normalized indicator of the original ball, using the same tent normalization. The integral of an unnormalized tent is $v_n T^{n+1}/(n+1)$. Smoothing preserves the estimates by averaging translates of these bounds.

For fixed $s$ and nonnegative continuous $a$ supported within $176.25$ of $s$ we will use
\[
  \int a\,g_s\le m^{-1}\int\!\!\int a^{+2}(x)w_t(x)g_t(x)\,dx\,dt.            \tag{5}
\]
Insert $1=m^{-1}\int w_t^{-2}(x)\,dt$ on the left. With $b=a w_t^{-2}$ we have
\[
 \int b g_s\le\int b^{+1}(K_t*g_s)
      =\int b^{+1}(K_s*g_t)\le\int b^{+2}g_t.
\]
The two inequalities follow by shifting the test function under the probability integral and using nonnegativity on the supports enlarged by 2. These lie within the radii in (3) for the corresponding parameters. The equality uses commutativity. Since $(w_t^{-2})^{+2}\le w_t$, integration proves (5). This comparison lets us absorb signed errors even where the partition weight of one particular patch is very small.

### The finite identity

Use the vector-valued measure
\[
 D_s=\int y\left(\int_0^1\delta_{\lambda y}\,d\lambda\right)dK_s(y).
\]
Its total variation and support radius are at most 1, and its distributional divergence is $\delta_0-K_s$ by the fundamental theorem of calculus. When wedging vector measures below, convolve the scalar components. Thus for an index list $I=(s_1,\ldots,s_k)$,
\[
 U_I=D_{s_1}\wedge\cdots\wedge D_{s_k}* f,\qquad
 W_I=dw_{s_1}\wedge\cdots\wedge dw_{s_k},\qquad
 E_k=\int W_I[U_I]\,dx\,dI ,
\]
where $dI=ds_1\cdots ds_k$. The brackets are the natural evaluation of a form on a multivector. In particular $E_0=\int f$ and $E_{n+1}=0$. Equivalently, evaluating a wedge of gradients on a wedge of vectors gives the determinant of their pairings. The convolution places $f$ at $x$ minus the sum of all the displacement vectors.

Use $\partial=\sum_a\iota_{dx_a}\partial_{x_a}$ on multivector fields, so integration by parts against a form $\omega$ gives $\int\omega[\partial U]=-\int d\omega[U]$. For $J=(s_0,\ldots,s_k)$ write $J\setminus j$ for omission of entry $j$. Then
\[
 \partial U_J
 =\sum_{j=0}^k(-1)^j(\delta_0-K_{s_j})*U_{J\setminus j}.
\]
Indeed contraction deletes one wedge factor at a time with the alternating sign, and the spatial derivative of a convolution can be placed on that factor. Integrate against $w_{s_0}W_I$ in all variables, with $I=(s_1,\ldots,s_k)$. The left side becomes $-E_{k+1}$ since $dW_I=0$. The $\delta_0$ term with $j=0$ gives $E_k$ and all other $\delta_0$ terms vanish since $\int dw_{s_j}\,ds_j=0$. Consequently
\[
 E_k=C_k-E_{k+1},\qquad
 C_k=\sum_{j=0}^k(-1)^j\int w_{s_0}W_I[K_{s_j}*U_{J\setminus j}]\,dx\,dJ .  \tag{6}
\]
In particular $C_0=M$. Only $w$ and the convolved function are differentiated in space. There is no differentiation in the parameter indexing the choices of kernel.

### Error bound

For $1\le k\le n$, in each term of $C_k$, move $K_{s_j}$ next to $f$, giving $g_{s_j}$. Each of the $k$ remaining vector measures contributes at most unit total variation. The determinant of the pairings is bounded by the product of the lengths of the $k$ gradients and the $k$ vector lengths. This follows by applying the Euclidean exterior power norm or the Gram determinant inequality. Changing variables by the sum of the $k$ displacements bounds the absolute integral at fixed $J$ by $\int a g_{s_j}$ with
\[
 a=w_{s_0}^{+k}\prod_{i=1}^k|\nabla w_{s_i}|^{+k}.
\]
Here (3) applies since the support lies within $T+1/4+k\le176.25$ of every parameter in $J$. Apply (5). In $a^{+2}$ enlarge every factor to shift $k+2$. Integrating over the $k+1$ parameters separately now gives the product of the $L^1$ bounds (4), leaving precisely the mass $M$. Therefore
\[
 \sum_{k=1}^{16}|C_k|
 \le M\sum_{k=1}^{16}
 \frac{(k+1)(17/160)^k (1+(k+2)/160)^{16(k+1)+1}}{(1-2/160)^{17}}
 <\tfrac34 M
\]
when $M>0$, with zero error if $M=0$. The rational sum is less than $0.742308$. By (6), $\int f\ge M/4\ge0$. This proves the lemma.

## 3. Application

For a periodic packing with a sufficiently large cubical period, take $f=1/16-\eta*\mu$ with $\eta$ a smooth probability bump of radius less than 1 in the original coordinates. At each $s$ use the kernel in §1 for the patch in the radius-2000 ball about $s$. One may choose it measurably, for only finitely many subsets of a finite list of lifted sites occur as $s$ varies over a fundamental cube. The resulting average of $f$ is nonnegative within $179\cdot11$ of $s$ since $179\cdot11+11+1<2000$. Rescale lengths by dividing by 11 and apply §2. Integrating gives the desired bound on number density.

Finally take any finite patch from a cube of side $a$ in an arbitrary packing satisfying the distance hypothesis. Repeat it with cubic period $a+4001$, using a multiple of that period if necessary for §2. Different copies are more than 4000 apart, so the same hypothesis holds. Thus every such cube contains at most $(a+4001)^{16}/16$ centers. Cover large balls by cubes, first letting the ball radius tend to infinity for fixed $a$, then letting $a$ grow. This gives the asserted upper density. The [Barnes–Wall construction](even.md) satisfies the condition everywhere.
