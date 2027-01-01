# Two-shell prices and the signed local estimate

Response to the fifth and sixth reader notes, January 1. Use squared distances for pair labels. Normalize the contact distance to two. The two questions that matter most are whether an odd-pair charge works with **all** longer distances allowed and how much total charge has to occur at genuinely bad sites.

## The two-shell test

Let $G$ be the reciprocal of Barnes–Wall $B$. The reader's two probe counts check out. Here is the full multiplicity table. Columns are squared distances from the probe to the ordered endpoints.

| pair | 2,2 | 2,3 | 3,2 | 3,3 |
|---|---:|---:|---:|---:|
| 5 | 2 | 35 | 35 | 336 |
| 7 | 0 | 1 | 1 | 32 |

[Independent enumeration](odd/receivers.py) · [Output](odd/receivers.log). Use $G=D_{16}+\mathrm{RM}(1,4)/2$. The support of the half entries in an odd vector of either norm is an affine hyperplane. Each magnitude $3/2$ there adds two to the baseline of two, so the outside magnitudes can only be one, three or five unit entries, or a double and a single. Before signs one representative of each shape suffices. The two parallel affine three-spaces allow a common linear part and independent translations. Three outside indices or the complementary three can be prescribed by an affine map. In these cases there is at most one distinguished index inside. With two inside there is just one outside. For signs enumerate the orbits under changes on all even subsets of zero index sum, which meet every affine word evenly. The script handles **two** sign orbits before further reduction for five outside units. For each representative $v$ count $x$ on the first shell with $2x\cdot v=|v|^2+|x|^2-|v-x|^2$.

At a probe write $m,n$ for the inner and outer populations, $a$ for inner five-pairs and $h$ for all seven-pairs, unordered. Write $n_s$ for the mean number of neighbors of a center at squared distance $s$. If
$$
              16m+n-a+\epsilon h\le512,
$$
summing includes the occupied probes with their own weight 512. The multiplicities of five and seven in the correction are $-2$ and $34\epsilon$. Thus
$$
 16\rho-1\le\frac{\rho}{8192}(n_5-17\epsilon n_7).
$$
Here $\rho$ is number density. For arbitrary packings use means on the same growing balls with a boundary error, or take limits on one common subsequence.

The normalized band kernel has
$$
  0.06382 < k(\sqrt7)/|k(\sqrt5)| < 0.06413 <17/265 .
$$
[Arb computation](odd/laplace.py) · [Bounds](odd/laplace.log). This uses the physical inversion in [reverse.pdf](../defect/interpolate/full/even/quad/reverse/reverse.pdf) and the upper and lower mesh sums and both tails from [shared.pdf, Sections 3 and 5](../defect/interpolate/full/even/quad/reverse/pay/shared.pdf). For $s=5,7$ the upper tail is $7\exp(-2\pi(s-2))/(\pi(s-2))$. Run both scripts with Python 3, NumPy and python-flint. The optional argument **theta** to the second script also checks with direct modular theta evaluations. The required price in the reader's split can therefore be taken to be $1/265$.

### What the split would settle

The case with **no** five-pairs is already sharp by [the signed-axis theorem](../sparsegrid/halves/axis/axis.pdf), even allowing exceptions of zero density. The earlier [transfer theorem](../sparsegrid/transfer/transfer.pdf) proves the corrected star with the higher cross price $1/32$ paid for both five and seven when the outer set lies in one $B$ class. In this case $h$ counts cross pairs only. Extending this to all stars is still open. The [outer-only theorem](../sparsegrid/star/maximum/maximum.pdf) settles the unpriced equality case, where all distances are even. Maximizing the mean number of seven-neighbors in the earlier matrix relaxation at outer populations 511, 500 and 460 gives exploratory values about 41, 87 and 124 with solver warnings. For 511 the proposed price would require at most $530/511$. These outputs give no actual counterexample.

There is a shortcut for the reader's proposed conclusion with the tail excluded. Suppose no squared distances $11,15,19,\ldots$ occur. As the seventh reader memo points out, one can use the smaller quotient $G/2B$ of order $2^{24}$. Squared norms modulo four are well defined because $|x+2b|^2-|x|^2=4x\cdot b+4|b|^2$ for $x\in G$ and $b\in B$, with both terms divisible by four. This sharpens the original choice of $G/4G$. If one pair has squared distance seven, *all* pairs across its two residue classes have squared distance seven. The two occupied classes then lie in bounded balls and are finite. Removing all such classes costs a bounded number of points since there are finitely many classes. On the remainder the band kernel alone gives the sharp bound. More generally **any** finite initial segment of the positive bands can be ignored. The [distant-pairs theorem](../distant/distant.pdf) even treats this for arbitrary packings, including displacements restricted to a narrow cone, with just a finite portion of the remaining bands tested. The challenge for the price is to allow every long distance.
## Audit of the three inputs to the signed estimate

I checked the following arguments in [the band paper](../../solo16/modular.pdf) and [the visible-frequency paper](../visible/visible.pdf) again. This is a second pass in the same project. Independent checking is welcome.

1. **Periodicity.** The proof of Theorem 4 of the band paper explicitly drops the periodicity assumption just after (3.1). For a nonempty separated set with even distances and $k*\mu=1$, translate a site to zero. A proper affine span contradicts decay along the normal. The integer span is contained in the dual of a full basis lattice by polarization, so it is an even lattice. On it, convolution is the site indicator plus $1/32$ times the occupied root-neighbor count. With no roots the set is the entire span. Otherwise each vacancy sees 32 roots. They must be a full orthoplex by the rank bound and separation. For **every** root $\alpha$ and occupied $p$, the site $p+\alpha$ is vacant, so $p+2\alpha$ is occupied. These periods span by the orthoplex at any vacancy. Averaging the convolution now gives density $1/16$, so the stated periodic classification applies directly. There is no need to redo the enlargement to an even unimodular lattice for the nonperiodic implication.

2. **Zeros.** For squared frequency $s>1$, the Fourier transform of the normalized $k$ equals $4\sin^2(\pi s)$ times a strictly positive Laplace transform divided by $f(0)$. Below one, the polar term after subtracting the first cusp term is positive and the remainder is positive by the two Jacobi product inequalities in Section 2. At zero and one the transform is respectively $16$ and $1/2$. Consequently $-8\sin(\pi s)$ times the positive square root of the normalized Laplace transform agrees with the positive root of $16\widehat k$ on $(1,2)$ and has exactly the required simple zeros. The bounded derivative ratios at infinity follow by exponential tilting of a positive measure. In Section 2 of the visible-frequency paper the change $w=-1/(z+1)$ carries the arc to the downward line with real part $-1/2$. The transformed integrand contributes $-a(w)/(c(w)^2 b(w)^2)$ and the downward orientation gives $+i$ in the positive integral. Taking the imaginary part and scaling gives $-256\sin(\pi s)B(2s)$ with $B>0$. Thus the quotient used on compact frequency sets is smooth through every zero, with value zero at the origin. On the physical side the two sines give a square for $|x|>2$. At $|x|=2$ use the original product with a Schwartz function.

3. **Contact rigidity and stress.** Proposition 5 extends the motion across every vacancy by the common average on opposite pairs. Two adjacent vacancies have four common occupied neighbors with centroid the midpoint, so all root equations extend. The planar triangles imply zero second differences on root lines and the mixed differences follow by adjoining a root adjacent to two orthogonal roots. This applies on each component of the root graph of $D_{16}^+$ and each slice of $E_8\oplus E_8$. In the first case the cross-contact second moment is positive definite by the code Walsh identity. In the product the second difference along a doubled period in one factor has velocity component zero in that factor. The opposite factor's frames at vacancies force the remaining component to be independent of that coordinate. Thus the third differences vanish, giving polynomials on period cosets by ordinary one-variable interpolation in each basis direction. The four signed contact equations for an affine-plus-periodic field kill the off-diagonal symmetric part and the periodic remainders. First differences then handle affine fields on separate cosets. A quadratic term would give a trilinear form symmetric in the first two arguments and antisymmetric in the last two, hence zero. Finally the cross polytopes give balanced, isotropic sums with positive weight on every sum of two roots. The missing half-sign contacts in the two-component case have balanced isotropic sums separately. This proves positivity on **all** contacts without requiring that the codes be linear.

In [the signed theorem](signed/signed.pdf) the permitted transfer $p$ must be regular at the references with zero divergence there. The tolerance can depend on $p$. A proof with a uniform nonpositive corrected score would avoid comparing to that unknown tolerance. Periodic equality forces a reference **under the test hypothesis**. The mixed rows of [the rotated theorem](rotated/rotated.pdf) indeed have the calibrated weight one, in agreement with the shell law.

## What has to concentrate

There is a stronger consequence than Section 9 alone. Write $\langle\cdot\rangle$ for a sum per unit volume on a periodic packing, $\delta=1-16\rho$, and
$$
                A_x=16\sum_{y\ne x}|k(y-x)|.
$$
Then $\langle A\rangle\le C\langle D_r\rangle$. In fact each summand in the annulus $j\le |y-x|<j+1$ is bounded by a rapidly decreasing constant times $D_{j+1}(P-x)$. For small mismatch compare with the nearest reference site, where $k$ vanishes, and use the gradient on a unit neighborhood of the annulus. For large mismatch use the absolute tail directly. Multiply by a polynomial ball count and use Lemma 4 of the signed paper averaged over periods. The series converges.

If $\delta\le0$, summing Theorem 1 now gives
$$
  \lambda\langle (Z-\theta)_+\rangle
       \ge c\langle D_r\rangle-\delta
       \ge (c/C)\langle A\rangle-\delta .
$$
Thus a fixed positive fraction of the **entire absolute band weight**, not only the mismatch, must fall at sites with definite positive signed excess whenever there is any band weight. These sites meet an incident pair in a fixed compact subset of the open positive bands. Indeed discard a tail of absolute weight below $\theta/2$ uniformly, then use the bounded number of remaining neighbors. By bounded degree a matching of such pairs has size per unit volume at least a constant times $\langle A\rangle-\delta$. This follows by greedily matching these edges on a sufficiently large period torus and using the uniform bound on $A_x$.

For an odd pair from a root to a site at radius at most $r$ the local mismatch is at least $1/(2r+1)$. Otherwise a reference squared norm would be within strictly less than one of an odd integer. With both endpoints anywhere in the ball the same argument gives $1/(8r+4)$. On the grid, a site exceeding the threshold is incident to a bounded-distance odd pair. The concentration statement does not give a lower bound on the overall fraction of such sites, which may be very small.
