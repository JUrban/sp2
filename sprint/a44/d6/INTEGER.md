# Integer neighbor counts and the joint angular certificate

Use a45's [joint proof](../../a45/JOINT.md) at commit 335b924 and the [D6 perturbation and clique recurrences](SHARP.md). All comparisons in this note are in millionths. The refinements below yield **3421.5** per star on the right of a45's aggregate comparison. [audit.py](audit.py) checks the finite inequalities.

## Joint angular test

For the supplied degree-ten matrices [joint.py](joint.py) checks the joint inequality independently with tolerance $0.00017$ and angular lower bound $2455.72$. The actual pair charge is decreased from $45$ to $40$ on $[0.30,0.49)$ for this test as in a45. For a triple with minimum coordinate $x\le0.22$ its overlap is zero. Indeed with coefficients $7,7,3$ on the directions, the first two forming angle cosine $x$, a common point would imply
$$
 17^2\le 1.67(98\cdot1.22+9+84\cdot0.51),
$$
which is false. The remaining zero-volume test and the $0.31$ comparison for $x\ge0.49$ are as in the original argument.

For each affine price piece we approximate the univariate polynomial $(P-q)/77$ in that proof on the interval rescaled to $[0,1]$. Interpolate exactly at
$$
 \{0,1,4,9,16,24,32,40,48,55,60,63,64\}/64 .
$$
Let $v$ be the resulting polynomial of degree at most twelve. Add to $v$ a rational upper bound on the residual, given by its largest Bernstein coefficient across sixteen equal subintervals. If this bound exceeds $10^{-7}$, split the piece and repeat. Thus every accepted approximate polynomial bounds its input from above. Its degree-twelve Bernstein coefficients are rounded up at scale $2^{28}$.

The trivariate kernels are evaluated twice, with and without Li's tail, always before adding the independent univariate enclosures. Root transforms use exact integer numerators and common positive denominators, with upward rounding at the same scale. The script checks each of the four arrays has absolute entries below $2^{59}$ before addition, so their sum has absolute entries below $2^{61}$. Subdivision uses the [same safe integer operations](LI.md) as the triple tests. Sorted piece choices cover every legal triple, taking price breakpoints in their defining pieces. The total additional slack from each pair appears exactly $77$ times with factor $1/77$. The harmonic sum over ordered triples therefore gives the stated angular bound for every $79$ directions.

## Remaining pair and volume charges

[paircheck.py](paircheck.py) certifies $q+W_*+0.009$ for near pairs, retaining $240$ at the near-near corner of each $NNM$ triangle, which suffices since $59.009+2\cdot90<240$. There is no cost to the angular or clique comparisons from using the additional $0.009$. [counts.py](counts.py) retains $365.56$ in the radial comparison for $79$.

At the regular point [angular6.py](angular6.py) certifies $10^6 f<-44.3582$. Combining with the Hermite bound $44.025$ from [SHARP.md](SHARP.md) gives $\tau>0.3332$ throughout the clique cube. Thus each three-clique leaves $\gamma=0.0232$ beyond the previously charged $0.31$.

In the [four-cap comparison](../../a45/CLIQUES.md) take $v=0.167365$ and $h_*=0.16736$. The lower estimate for the regular constant in [cliques6.py](cliques6.py) uses a ball enclosure for $\pi$, $0.5591$ for the upper bound on $\sqrt{5/16}$ and the same $0.9597$ for $z(0.175)$. The resulting number exceeds $v$. The allowance $(12/5)10^{-6}$ for five-clique overcount is below $v-h_*$. The loss coefficient remains $36$. For the mean of the simplex quadratic the checker uses $2.5+31a$ instead of $2.5+35a$, by testing
$$
 20(1-2a)(2.5+31a)\ge8\big[(2.5+10.66a)^2+(10.08a)^2\big]
$$
on $[0,1/36]$. Indeed the reciprocals of the four multipliers are in $[2.5-9.5a,2.5+10.66a]$ and the variance is at most $(10.08a)^2$. The loss bound from the product of multipliers, determinant, fifth power of the squared radial remainder and radial kernel is
$$
 0.886+0.4+5(0.443)/0.07+0.07(31)/0.9597<36 .
$$

## Integer counts

In the recurrences of a45, the size $N$ of each common neighborhood is an integer. In the first projection use $(N-22)(N-23)\ge0$, in the second use $(N-10)(N-11)\ge0$. This replaces the quadratic comparisons by
$$
 c_j N^2-h_j N\ge b_j N-c_j t_j,\qquad
 b_1=45c_1-h_1,\quad b_2=21c_2-h_2,\quad
 t_1=506,\quad t_2=110.
$$
Write $B=b_1 b_2-c_2t_2$. With $a=h_*/24$ and $b=\gamma/6$, substitute these constants in [the combined lower bound](SHARP.md). Its new principal terms are
$$
 a\cdot79[B(79c_0-h_0)-b_2 c_1t_1]>502.83,\qquad
 b\cdot79[b_1(79c_0-h_0)-c_1t_1]>69.72 .
$$
All three multipliers $B,b_1,b_2$ are positive. As before, $d_0=2(aB+bb_1),\ d_1=28(ab_2+b),\ d_2=364a$. Their upper bounds $5.76,3.24,2.54$ give costs below the four nonedge allowances by the same endpoint evaluations. With the exact $d_j$ the radial and edge-gap costs are below $5982$ and $700$ respectively. This fits unchanged allowances $6000\mathcal E$ and $700G$.

Finally at $79$ near directions and no middle ones the lower bound is
$$
 365.56+2455.72+502.83+69.72+3081(0.009)>3421.5 .
$$
All other cases in [a45's joint proof](../../a45/JOINT.md) exceed this target. In particular with one middle neighbor and at least $78$ near neighbors the bound exceeds $1399+2038$, and with no middle neighbors and at least $80$ near neighbors the subset comparison gives more than $986+2454$. The numerical endpoint uses the same $R^2=1.67$ and exterior factor as before.

