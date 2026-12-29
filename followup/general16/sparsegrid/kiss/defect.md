# Eight missing incidences

29 December, 08:31 UTC. Work following the [contact proof](plan.md). The bound of 4320 and moment identities below have short proofs. The one-missing-contact question is under investigation.

Take a star of $4320-h$ contacts in $G$. In the 4320 contacts of $L$, let $M$ be the missing set. Let $X$ be the contacts outside $L$. Join $p\in M$ to $q\in X$ for $p\cdot q=3$. The neighbors of $q$ have the form $q-v_j$ where the eight $v_j$ are orthogonal roots in one frame, summing to $2q$. For $p\in M$ put
$$
 d_p=8-k_p,\qquad e_p=6p-\sum_{q\sim p} q.
$$
Here $k_p$ counts its neighbors. The [first proof](plan.md) gives $\sum d_p=8h$. We have
$$
 e_p\cdot p=3d_p,\quad
 \left|e_p-\tfrac34d_pp\right|^2\le d_p(8-d_p)/4,\quad
 |e_p|\le\sqrt{2d_p(d_p+1)}\le2d_p .
$$
In particular $e_p=0$ at $d_p=0$. At $d_p=1$ the seven displacements $v=q-p$ are orthogonal and $-2p-\sum v$ is an eighth orthogonal root. Indeed it is in $G$, has product $-1$ with $p$ and squared norm at most two by nonpositivity, so equality and orthogonality hold. In that case $e_p$ itself is an external contact candidate.

Put $S=\sum_M p-\sum_X q$ and $\Delta=\sum_M pp^t-\sum_X qq^t$. Summing the equations at $p$ and at $q$ gives
$$
 14S=\sum_{p\in M}(d_pp+e_p),\qquad 6\Delta=\sum_{p\in M}p e_p^t.
$$
Here $\sum_{p\sim q}p=6q$. At $h=0$ this proves the star has zero sum and covariance sum $1080 I$. At $h=1$, $S\in G$, $|S|\le16/7$, $\Tr\Delta=4$, $\Delta z\in G$ and $z^t\Delta z\equiv S\cdot z\bmod 2$ for all $z\in L$.

## Parity on labels

Label $p$ by $\bar p\in L/2G$. For each $q$ its eight neighbors have labels forming a three-dimensional affine space avoiding zero. To see this, orient the singular label of $q$ as the frame of signed coordinate vectors scaled by $\sqrt2$. Then $\sqrt2 G$ becomes the usual $L$ and $\sqrt2 L$ becomes $2G$. Since $2q$ belongs to the original $L$ the scaled $q$ has affine parity. More explicitly, its label in the scaled coordinates is represented by $2e_i$ modulo $2G$, so it has integer coordinates with affine parity and sum two modulo four. Its squared norm is eight. It cannot have just two entries of magnitude two. It has eight signs on an affine hyperplane. Each neighbor changes one sign. In $2G/2L$, changing two signs is determined by the binary sum of their positions. The eight labels therefore form a flat.

For $h=1$ the eight labels repeated with multiplicities $d_p$ have the property that every binary linear functional is nonzero a multiple of four times. This follows by subtraction of the eight-label neighborhoods. Also the labels are nonzero. The evaluations form a doubly even binary code of length eight. Thus the labels are a whole affine flat of dimension $r\in\{0,1,2,3\}$, repeated $8/2^r$ times. Indeed averaging the number of ones over all functionals gives four, so there is an all-ones word. The only other possible weights are zero and four, and Fourier inversion gives uniformity on the affine span. The all-ones word ensures this span misses zero.

For every binary polynomial $f$ of degree at most two on labels we also have
$$
             \sum e_p f(\bar p)\in 2G .
$$
Use representatives zero and one. The term $6p$ vanishes modulo $2G$ and the coefficient on each selected $q$ is even by the three-flat property.
