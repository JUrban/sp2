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
