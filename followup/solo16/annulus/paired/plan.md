# Reducing the cutoff to ten with paired contacts

This is a research plan, updated to reflect the correction for height four in the revised paper. For unit balls suppose the positive squared distances below 10 are 4,6,8. Require that every contact at every center has its opposite, allowing arbitrary arrangements and no other restrictions. This is a new assumption compared to [the four-distance argument](../twelve/twelve.pdf). The goal is the same sharp density bound.

## Why pair the contacts?

The simple two-point angular bound for a single contact set permits 4992 contacts. The three-distance restriction on the packing only forces distinct contact products into $[-4,-1]\cup\{0,1,2\}$. In trials even the three-point relaxation on a coarse grid still permits over 4700. With pairing, nonopposite contacts pair integrally with absolute product at most two and hence the 4320 and moment bounds apply. Also contacts pair integrally with steps of squared length six because one of the two opposite distances always has square below 10 unless the product vanishes.

## The marked configuration

Fix a center zero and a partner $w$ with $|w|^2=8$. In every contact line choose the step $v$ so $a=w\cdot v\ge0$. Possible values are $[0,1]\cup\{2,3,4\}$. Mark the line if $a$ is nonintegral. The level four must be included. If $w\cdot u=4$, every marked line has product zero with $u$. Indeed, otherwise choose its sign with product one or two. At $u$ the step to that signed point has squared length six or four, while $w-u$ is a contact. Pairing forces integral product there, impossible. There is a crucial restriction when one value is three and another is marked. Let $u$ have $w\cdot u=3$, and orient the marked $v$ either way. If $v\cdot u=2$ then $v-u$ is a contact step at $u$ and $w-u$ has squared length six there. Their product must be integral, impossible. Thus no marked line has absolute product two with any line at level three.

The numerical semidefinite test in this directory proposes
\[
  N+.01 B\le2161.24
\]
where $N$ is the number of contact lines and $B$ the number of marked lines for this partner. Project onto $w^\perp$ and use the spherical harmonics of degrees zero through six. The seven normalized matrices act on five isolated levels and polynomials on the marked interval. For $N<2160$ this would give $B\le 100(2160-N)+124$. At $N=2160$ use also the frame and parity ideas of [the integrality argument](../ten/ten.pdf). Each frame has total squared product 16. In a frame based at a maximum-product root $A$, either $A=1$ and all axes have product of absolute value one, or $A>1$ and all sums with the other nonnegative axis products are integral. The same argument as there forces $2A$ integral. The congruence using $Q$ then gives $512\mid B$, so $B=0$.

## Balancing exceptional pairs along a line

Each contact step defines a whole infinite line of equally spaced centers. For a fixed partner the squared distances along this line are $s_j=A+Bj+4j^2$ indexed from a closest center, with $0\le B\le4$ after a possible reversal. Two consecutive even values force every value even. If any value is exceptional, the closest value is 8 with $0<B<2$, or at least 10. Only the three indices $-1,0,1$ can contribute at squared distances below 16.

Use the Fourier pair of the four-distance proof. Keep its transfer by the nonnegative polynomial $W$ above 16 and send to the first exceptional neighbor in either direction, in one or two steps. Below 16 the contact projection polynomial may now be even, because all contacts are paired. Sum the signed polynomial values over the whole line for $s_j<16$ exceptional and add the incoming weights from above 16. Require a nonpositive total, except for $A=8$ where we need a small allowance. Such a line is marked at its closest center, so the preceding estimate controls all these costs. An angular average combined with the deficit estimate pays for replacing the spherical mean by the actual values. Need to check the continuum with outward rounding, and refine the two-shell inequality at the same time.

This family of arguments is motivated by combining local weighted counts in dimension four with modular Fourier transforms in dimensions eight and twenty-four. Unlike those sharp density theorems it does not yet cover all packings.
