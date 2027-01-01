# An integer obstruction on the sphere of squared radius three

Let $Y\subset\mathbb R^{16}$ be on this sphere and have all distinct squared chord lengths in $\{4,5,\ldots,12\}$. This includes the points at squared distance three from a vacancy of any grid $U/\sqrt2$ with $U$ even. **There are at most 671 points.** The proof needs neither a prescribed grid nor a sign rule. The target for a sharp one-sphere bound is 512. The gap here is large.

Rescale the points by $\sqrt2$, so $x$ is the inner product of norm-six vectors and takes the values $-6,-5,\ldots,2$ and $6$. Put
$$
p(x)=(x+3)^2(x+1)x(x-2).
$$
Its coefficients in the zonal basis $P_i(x/6)$ of the sphere in $\mathbb R^{16}$, normalized at one and in ascending degrees, are
$$
 81/4,\quad 252,\quad 4455/4,\quad 34380/11,\quad 4590,\quad 49572/11.
$$
This follows by the recurrence $P_0=1$, $P_1=t$, $(j+14)P_{j+1}=(2j+14)tP_j-jP_{j-1}$. On the integer off-diagonal values $p$ is nonpositive. Summing and applying the spherical harmonic addition formula gives
$N^2(81/4)\le Np(6)$, or $N\le672$ for the cardinality.

At 672 all off-diagonal products belong to $D=\{-3,-1,0,2\}$, and all nonconstant harmonics of degrees one to five sum to zero. Consequently sums of polynomials through degree five equal their uniform spherical averages times 672. At any point $u$ the counts at products $-3,-1,0,2$ are $56,216,210,189$. Indeed these numbers give the moments through degree three on including $u$ itself, namely $672,0,672\cdot36/16,0$. The Vandermonde system is invertible.

Project the 56 vectors at product $-3$ orthogonally to $u^\perp$ and rescale to unit length. Their second moment matrix is $(56/15)I$. For any traceless quadratic form $Q$ on $u^\perp$, sum
$$
 Q(\operatorname{proj}_{u^\perp}v)\,(x+1)x(x-2),
 \qquad x=u\cdot v
$$
over the code. Its spherical integral is zero by rotation about $u$, the point $u$ does not contribute, and only the 56 projections survive with a common nonzero weight. This gives the asserted scalar matrix by taking its trace.

Taking the quadratic form of this matrix in the direction of one projected unit vector gives a sum of squares of products $(2v\cdot w-3)/9$. Thus $81\cdot56/15$ would be an integer. It is not.

The [numerical triangle test](triangle.py) shows why the equality obstruction by itself may have little effect on density. Run with NumPy, SciPy, CVXPY and Clarabel. No numerical optimization is used in the proof.
