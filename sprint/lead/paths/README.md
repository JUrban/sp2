# Finite bounds from weighted representation graphs

The input here is [OpenAI, *Ten Advances*, Ch. 2, §§4–6](https://cdn.openai.com/pdf/ten-proofs-oai.pdf#page=50), particularly the equivariant embeddings (54), reciprocity (55), symmetric transition matrix (56), and the explicit two-row formula (81). We retain the exact constant coefficient in the projection construction. We also allow arbitrary nonnegative vectors that pass a componentwise inequality. This permits optimization of the finite bound and certification with rounded numbers.

## A finite variational inequality

Use a finite collection of inequivalent orthogonal irreducible representations $V_i$ of $SO(n)$ with dimensions $D_i$ as in that input. Let $E_x$ be the transported copy of one irreducible stabilizer representation of dimension $d$. For each selected index there are isometries $\phi_{i,x}:E_x\to V_i$ with the equivariance specified there. Write $T_{ij}$ for the directed transition probabilities and $J_{ij}=\sqrt{T_{ij}T_{ji}}$ for the symmetric edge weights. We may drop any ambient vertices and incident edges.

Take $s\in(0,1)$, a nonzero vector $v\ge0$, and require
$$
 r=(J-sI)v\ge0,\qquad v^T r>0 .
$$
Then the maximum size of a unit spherical code in $\mathbb R^n$ with inner products at most $s$ satisfies
$$
 A(n,s)\le \frac{(1-s)(\sum_i\sqrt{D_i}v_i)^2}{d\,v^T r}.
 \tag{1}
$$
In particular for a Perron eigenvector the ratio multiplying $(1-s)/(d(\Lambda-s))$ is the squared projection of $(\sqrt{D_i})$ on the Perron line, at most $\sum_i D_i$.

**Proof.** Set $K_i(x,y)=\phi_{i,x}^*\phi_{i,y}$, an operator from $E_y$ to $E_x$, and $t=x\cdot y$. The kernel
$$
 t K_i-\sum_j T_{ij} K_j
$$
is positive semidefinite on these fibers. Indeed the maps $Y\mapsto x\otimes\phi_{i,x}Y$ give the first Gram kernel. Projecting onto the mutually orthogonal coordinate summands in (54) gives exactly the subtracted kernels. The remainder is a Gram kernel as well. By reciprocity, for $K=\sum_i \sqrt{D_i}v_i K_i$,
$$
 (t-s)K=\sum_i\sqrt{D_i}r_i K_i+K_{\rm rem}
$$
where $K_{\rm rem}$ is positive semidefinite. The scalar kernel
$$
 F(x,y)=(t-s)\operatorname{tr}(K(x,y)^*K(x,y))
$$
is therefore positive semidefinite. Indeed the pointwise Hilbert–Schmidt inner product of any two such real Gram kernels, with maps $L_x$ and $M_x$, is the scalar Gram kernel of $L_x M_x^*$. This also proves positivity for each summand.

By equivariance $F$ is zonal. Its constant coefficient is at least the contribution of the displayed sum, since the double integral of the remaining positive semidefinite scalar kernel is nonnegative. For uniform spherical probability $\sigma$,
$$
 \int\phi_{i,x}\phi_{j,x}^*\,d\sigma(x)
 =\begin{cases}(d/D_i)I,&i=j,\\0,&i\ne j.\end{cases}
$$
The integral intertwines inequivalent representations when $i\ne j$. When $i=j$ the self-adjoint intertwiner is scalar by invariance of its eigenspaces, and its trace is $d$. Squaring the Hilbert–Schmidt norm gives the double integral of $\operatorname{tr}(K_i^*K_j)$. Consequently $F_0\ge d^2 v^T r$.
The diagonal is $(1-s)d(\sum_i\sqrt{D_i}v_i)^2$, and the off-diagonal entries on a code are nonpositive. Subtracting the constant coefficient preserves positive semidefiniteness by centering the scalar Gram map, because its spherical mean pairs equally with the map at every point. Summing over the code proves (1).

The condition $r\ge0$ is automatic at a positive optimum of the following variational problem:
$$
 \max\{v^T(J-sI)v:\ v\ge0,\ \textstyle\sum_i\sqrt{D_i}v_i=1\}.
$$
Indeed first-order stationarity on the support gives $r_i=\sqrt{D_i}\,v^T r$ there, and off the support $r_i=(Jv)_i\ge0$. This suggests solving a linear system on each candidate support. A rigorous bound needs only a witness satisfying (1), irrespective of optimality.

## Packing by annular projection

Take a packing at separation 2 and put $R=\sqrt{2/(1-s)}$, $a=\max(0,2s-1)$. About any test point take the centers at radii in $(aR,R)$. Radial projection gives a code with inner products at most $s$. In fact if $r\le r'$ are the two radii then the cosine bound $(r^2+r'^2-4)/(2rr')$ increases with $r'$. At $r'=R$ it is at most $s$ because $(R-r)^2\le4(1-r/R)$. Averaging over test points, or integrating the annulus indicators for centers in large balls and allowing a boundary of width $R$, gives the unrestricted density bound
$$
 \Delta_n\le \frac{A(n,s)}{1-a^n}\left(\frac{1-s}{2}\right)^{n/2}.
 \tag{2}
$$
This allows $s>1/2$ in the finite graph search without changing dimension.

## Checking any trial vector by integers

In particular, the stationarity argument above **removes the componentwise test**. For every $v\ge0$ with $v^T(J-sI)v>0$, normalize by $\sum \sqrt{D_i}v_i$ and take a maximum on the resulting compact simplex. The maximum supplies a new witness satisfying (1) with a right hand side no larger than the one computed for $v$. This holds whether or not $v$ passes the componentwise test. It permits a verifier to use any approximate eigensolver or linear solver to *suggest* a trial vector. The proof uses the resulting integers only.

For integer $v_i\ge0$, compute a lower bound for $2^{60}J_{ij}$ by taking the integer square root of the floor of $2^{120}T_{ij}T_{ji}$. The diagonal term uses exact rational $s$. For an upper bound on the linear functional, choose a power of two $M$ so that $D_i/M^2\le1$ for every $i$. Use
$$
 \sqrt{D_i} \le M2^{-90}\left(1+\left\lfloor\sqrt{\lfloor 2^{180}D_i/M^2\rfloor}\right\rfloor\right).
$$
The final rational expression and the projection power in (2) can be enclosed by Arb. Dimensions may instead be enclosed directly and their square roots taken with Arb.

## Certifying a block of dimensions from its endpoints

Fix the integer vector $v$ and a support of pairs $(i,j)$, $i\ge k\ge j\ge0$. Use (81) in the reference for $T$ as in [verify.py](verify.py). With $h_i(n)=(2i+n-2)\binom{n+i-3}i/(n-2)$ the dimensions are
$$
 D_{ij}=h_i(n)h_j(n-2)\frac{(i-j+1)(i+j+n-3)}{(i+1)(i+n-3)},\qquad d=h_k(n-1).
$$
All these expressions extend to positive functions of real $n\ge8$ on the selected edges and vertices. Set
$$
 A(n)=\log\frac{(\sum v_{ij}\sqrt{D_{ij}})^2}{d\|v\|^2},\qquad
 Q(n)=\log\frac{v^T Jv}{\|v\|^2} .
$$
We assume $v\ge0$ and some edge has two positive entries. On any interval $[l,h]$ with $l\ge8$, put $B=\max(i+j+4)$ over the vertices. Then
$$
 A''\ge-B/(l-5)^2,\qquad Q''\le6/(l-5)^2.
$$

Indeed the second derivative of the logarithm of a positive sum is the weighted mean of the individual log second derivatives plus the variance of the individual log derivatives, with weights proportional to the summands. In $D_{ij}/d$ at most $i+j+4$ numerator factors depend on $n$, each of the form $n+c$ with $c\ge-5$. There are $i+1$ and $j+1$ from the harmonics, one from the correction, and one from dividing by $d$. Denominator factors help the lower bound. Applying the positive sum formula to $\sum v_{ij}\sqrt{D_{ij}/d}$ proves the first inequality.

Each $T$ on an edge has at most two such numerator factors and at most two denominator factors. Hence the edge weight $J_{ij}$ (here $i,j$ index vertices) has log derivative bounded in absolute value by $2/(l-5)$, and log second derivative at most $2/(l-5)^2$. Bounding the variance by the second moment proves the other claim.

Write $t=(n-l)/(h-l)$, $R=(n-l)(h-n)/(l-5)^2$. Linear interpolation therefore gives
$$
 A(n)\le(1-t)A(l)+tA(h)+BR/2,\qquad
 Q(n)\ge(1-t)Q(l)+tQ(h)-3R .
$$
Take the resulting upper and lower bounds as $a$ and $\log\lambda$, respectively, using outward rounded endpoint data. Take $s=\lambda-2(1-\lambda)/n$. Where $1/2<s<1$, applying (1) with the variational argument and then (2) gives
$$
 \Delta_n\le \frac{(1+n/2)e^a}{1-(2s-1)^n}\left(\frac{1-s}{2}\right)^{n/2}.
$$

### Reproduction

[blocks.py](blocks.py) uses the middle dimension to propose one rounded nonnegative integer vector via [fast.py](fast.py), then proves the upper bounds for $A$ and lower bounds for $Q$ at both ends using that same vector. The quoted trial shift is only used to construct the integers. Any errors in the numerical linear solve can only produce a failed check or a weaker bound. The powers in the last formula are evaluated one dimension at a time with directed arithmetic. The checker requires python-flint and SciPy and must run with assertions enabled.


### Radial refinement adopted for the tables

[Astra 34's radial proof](../../a34/blocks.md) improves the last displayed inequality for the very same block witnesses. For $n\ge2000$ and $3(B-3)\le n-4$ we replace the denominator $1-(2s-1)^n$ by **1.885** in the checker. This is valid because the final lower bound in that proof is increasing for $n\ge2000$ and at 2000 exceeds
$$
 2001/2002+.886226\cdot(2000/2001)\sqrt{2002/2003}-10^{-12}>1.885 .
$$
Here $1001\cdot .95^{1000}<10^{-12}$ and $\sqrt\pi/2>.886226$. The checker applies both integer restrictions to each whole block. The certificates still need just two endpoint costs and two Rayleigh bounds.

### Interpolation used in the released checker

[The stronger interpolation proof](../../a53/interpolate.md) shows that the cost $A$ is convex and $\sqrt{n-5}\,e^Q$ is concave in $\log(n-5)$ whenever $4B\le l-5$. Every block here satisfies that stronger restriction. We therefore interpolate the two quantities in this logarithmic variable and use no additive remainder. In particular with $t=\log((n-5)/(l-5))/\log((h-5)/(l-5))$ the checker takes
$$
 a=(1-t)A(l)+tA(h),\qquad
 \lambda=\frac{(1-t)\sqrt{l-5}\,e^{Q(l)}+t\sqrt{h-5}\,e^{Q(h)}}{\sqrt{n-5}} .
$$
The endpoint data are rounded in the directions specified above. The radial improvement then applies without change.
