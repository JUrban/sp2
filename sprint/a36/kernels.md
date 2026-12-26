# Local evaluation of two-row representation kernels

We use the real orthogonal representation spaces and coordinate probabilities of the [two-row construction](../lead/paths/README.md), from OpenAI, *Ten Advances*, chapter 2, especially (54), (55), (77) and (81). Write $T$ for the **full** directed transition matrix at stabilizer degree $k$, $D_{ij}$ for the dimension at $i\ge k\ge j\ge0$, and $d=h_k(n-1)$ for the stabilizer dimension. Here $h_a(m)$ denotes dimension of degree-$a$ spherical harmonics in $m$ variables.

Let $P_{ij}(x,y)=\phi_{ij,x}^*\phi_{ij,y}$ in the notation of that construction. The coordinate Gram identity on the full graph is exact,
$$
 t P_{ij}=\sum_{uv} T_{ij,uv}P_{uv},\qquad t=x\cdot y.
$$
Indeed, the sum of the directed weights equals one, so the positive semidefinite remainder has zero diagonal and vanishes. We can eliminate every row $j>0$ from a finite linear combination of the $P_{ij}$ using this identity at $(i,j-1)$, dividing by the positive weight to $(i,j)$. This is **reduce_rows** in [kernels.py](kernels.py). Each elimination lowers the second index, with at most a unit change in the first index or a factor of $t$.

## The finite bound and mass

On a chosen finite support $S$ solve $(T_S-sI)w=\mathbf1$ and check $w>0$. Extend by zero off $S$. Put
$$
 K=\sum_{ij\in S}D_{ij}w_{ij}P_{ij},\quad
 B=\sum_{ij\in S}D_{ij}w_{ij},\quad
 p(t)=\|K(x,y)\|_{\rm HS}^2,\quad F(t)=(t-s)p(t).
$$
By [the graph proof](../lead/paths/README.md), $F$ is positive definite with $F(1)=(1-s)d B^2$ and $F_0\ge d^2 B$. Also
$$
 M_p=\int p\,d\mu=d^2\sum_{ij\in S}D_{ij}w_{ij}^2
$$
by the same Schur orthogonality identity. These imply the base factor $(1-s)B/d$ and supply the mass for [the radial proof](radial.md). The remaining input is a finite Taylor expansion of $p$ near $s$.

## One-row functions

Set $x=e_1$ and write $y$ as a rotation of $x$ through angle $\theta$ in the first two coordinates. Identify the fibers using that rotation. In the one-row ambient space of scalar degree-$i$ harmonics, $P_{i0}$ is the compression of the rotation to the degree-$k$ branch for the rotations fixing $e_1$. Under rotations fixing both axes this branch splits into degrees $r=0,\ldots,k$ in the remaining $n-2$ coordinates. Each occurs once and the operator acts by a real scalar $p_r(t)$, with $t=\cos\theta$. The index $i$ is temporarily suppressed.

A useful description of the $r$ component is to use the **residual-invariant** harmonic line in dimension $N=n+2r$, of total degree $I=i-r$ and branch degree $h=k-r$ under the rotations fixing $e_1$. Here residual refers to the last $N-2$ coordinates. Indeed the original harmonic functions of type $r$ have the form
$$
 Y_r(z) f(x_1,x_2,w),\qquad w=|z|^2,\qquad z\in\mathbb R^{n-2}
$$
for a harmonic polynomial $Y_r$ of degree $r$. The Laplacian in $z$ reduces to $4w\partial_w^2+2(n-2+2r)\partial_w$ on $f$. This holds for both the total and the transverse harmonic decomposition. More explicitly the homogeneous expansion into powers of $x_1$ times transverse harmonics times powers of $x_2^2+w$ carries each transverse degree $k$ to degree $k-r$. The inner product reduces by integrating $Y_r^2$ over residual directions, which contributes a constant and $w^r$ to the radial measure. Thus the effective invariant line has the same normalized rotation coefficient. This also follows by twice applying harmonic separation as in §5 of the cited chapter.

Write $L=x_1\partial_2-x_2\partial_1$ and $R=e^{\theta L}$. For a unit vector $v$ on this invariant line, $p_r=\langle v,Rv\rangle$. Write $C=I(I+N-2)$, $\lambda=h(h+N-3)$ and $A=1-t^2$. The recurrence is
$$
 \begin{split}
 A\big(Ap_r''-(N-1)t p_r'+C p_r\big)&=2\lambda(p_r-t p_{r+1}), \tag{1}\\
 (\lambda+N-4)p_{r-1}&=\lambda p_{r+1}+(N-4)(t p_r-Ap_r')\quad(r\ge1). \tag{2}
 \end{split}
$$
The term with $p_{k+1}$ always has coefficient zero. At $r=k$ take $p_k$ equal to the normalized Gegenbauer polynomial of degree $i-k$ in dimension $n+2k$, by the fixed-line addition formula. Equation (2) therefore constructs all $p_r$ as polynomials of degree at most $i-r$. Consequently the eliminated expression for $K$ has scalar blocks of degree at most $\max_{ij\in S}(i+j)$. Their squares summed with multiplicities $h_r(n-2)$ give $p(t)$.

## Derivation of (1) and (2)

The following short calculation uses only coordinate rotations. Let $m=N-2$ and $X_{ja}=x_j\partial_{z_a}-z_a\partial_{x_j}$ for $j=1,2$ and $1\le a\le m$. On residual-invariant functions set $D_j=2x_j\partial_w-\partial_{x_j}$, so $X_{ja} f=z_aD_j f$. Identify the copy with coefficient $z_1$ with functions $g(x_1,x_2,w)$ by the map $g\mapsto z_1g$, and use the induced spherical inner product. This space is the invariant space with dimension raised by two and degree reduced by one, up to a constant in the inner product, by the preceding argument. Define $T_j f=\sqrt m\,D_j f$ into this coefficient space. Its adjoint is
$$
 T_j^* g=-\frac{1}{\sqrt m}(m x_j g+wD_jg).
$$
Indeed the $X_{ja}$ are skew-adjoint, and the sum of $X_{ja}(z_a g)$ over $a$ is $m x_jg+wD_j g$. These maps stay in the indicated harmonic spaces because rotations commute with the Laplacian.

For the forward transition take $Z_j=T_j$. On the invariant source space the identities are
$$
 \begin{aligned}
 Z_2^*Z_2 v&=\lambda v, &
 Z_1^*Z_1+Z_2^*Z_2&=C+L^2, &
 Z_2^*Z_1-Z_1^*Z_2&=-(N-2)L.
 \end{aligned}
$$
The first two are the transverse and total rotation Casimirs, since $T_j^*T_j=-\sum_a X_{ja}^2$ on invariant functions. The standard spherical harmonic Casimir follows by separating the Euclidean Laplacian in polar coordinates. The last identity follows from $[X_{2a},X_{1a}]=L$ or the displayed adjoint formula. As $T_2$ preserves the original transverse harmonic degree, $Z_2v/\sqrt\lambda$ when $\lambda>0$ is the corresponding unit vector for the next residual degree.

For the backward transition ($r\ge1$) take $Z_j$ to be the adjoint of the analogous forward map from dimension $N-2$, total degree $I+1$. The source is now identified with that coefficient space. A constant change of the source inner product can equivalently be implemented by the isometry rescaling the vectors. On this space one has
$$
 \begin{aligned}
 Z_2^*Z_2v&=(\lambda+N-4)v, &
 Z_1^*Z_1+Z_2^*Z_2&=C+2(N-4)+L^2, &
 Z_2^*Z_1-Z_1^*Z_2&=(N-6)L .
 \end{aligned}
$$
In fact, applying the lower-dimensional $T_j$ to its adjoint yields the current $T_j^*T_j$ plus $(N-4)I_{\rm op}$ by the product rule, since $D_jw=2x_j$ and $D_jx_j=-1$. The mixed commutator follows in the same way, using $[D_1,D_2]=0$. The image under $Z_2$ is the preceding residual degree line, since it is adjoint to the transverse-branch preserving map.

In both cases $RZ_2=(tZ_2+\sin\theta\, Z_1)R$ by covariance. Put $Z_2^*Z_2v=\eta v$, $\sum_j Z_j^*Z_j=C_*+L^2$, $Z_2^*Z_1-Z_1^*Z_2=\kappa L$. Write a dot for differentiation in $\theta$ and $u=\sin\theta$. Expanding $\langle v,R Z_2^* Z_2 v\rangle=\eta p_r$ gives
$$
 tu\langle v,(Z_2^*Z_1+Z_1^*Z_2)Rv\rangle
 =u^2((2\eta-C_*)p_r-\ddot p_r).
$$
It follows that
$$
 2t\langle Z_2 v,R Z_2v\rangle
 =2\eta p_r-u^2(C_*p_r+\ddot p_r)+tu\kappa\dot p_r.
$$
For the forward map the left side is $2t\lambda p_{r+1}$, giving (1) since $\dot p_r=-u p_r'$ and $\ddot p_r=A p_r''-t p_r'$. Subtract the forward equality from the backward one to get (2), initially for $t\ne0$, then everywhere by continuity.

## Computation

[lower.py](lower.py) evaluates (2) downwards at $s$, together with its first derivative using (1) to remove $p_r''$. The initial Gegenbauer derivative follows from $(1-t^2)G_a'=a(G_{a-1}-tG_a)$. Further Taylor coefficients are then determined successively. At residual degree zero divide the right side of (1) by $A$ as Taylor series and solve for the next coefficient of $p_0$. At every positive residual degree (2) already gives the next coefficient of $p_r$ from the previous two levels of Taylor coefficients. The interval calculation in [table.py](table.py) uses order 27 and $T=11$. Only the successful sign at the chosen $D$ enters the proof. The search for $D$ need not find a largest feasible value.
