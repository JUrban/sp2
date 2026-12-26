# A sharp bound for arbitrary unions of rotated checkerboards in dimension 16

At minimum separation $\sqrt2$, a disjoint packing union of isometric copies of $D_{16}$ has at most **32** copies, hence maximum number density **16**. Translations and orthogonal frames are arbitrary. This adds a row to the [union theorem](../../geometry/unions.md), whose first-moment count becomes vacuous in dimension 16. The proof uses two shells of the dual lattice.

At equality, use the origin and axes of any constituent frame. Every site of every copy lies in the resulting half-integer grid. For each of the other copies, every site has exactly 8 or 16 half-odd coordinates. When all the copies are translates of one lattice, their phase words form an antipodal Hadamard code.

## A pointwise polynomial

For $x\in\mathbb R^{16}$ set $c_i=\cos(2\pi x_i)$ and
$$
 z=\sum_i c_i,\qquad T=\sum_i(1-c_i^2),\qquad
 F(x)=z^2+16z+T=16+16z+2\sum_{i<j}c_i c_j.
$$
We claim $F(x)\le0$ whenever $\operatorname{dist}(x,D_{16})^2\ge2$, with equality only on the indicated two sets of half-grid phases.

Let $a_i\in[0,1/2]$ be the coordinatewise distances to an integer, $m=\max a_i$, $Q=\sum a_i^2$. Correcting the parity of the rounded point if necessary gives
$$
 2\le D:=\operatorname{dist}(x,D_{16})^2\le Q+1-2m.
$$
Thus $Q\ge1+2m$, and
$$
 D\le\sum_i w(a_i),\qquad w(a)=\frac{2a^2}{1+2a},
$$
since $\sum_i(w(a_i)-a_i^2)\ge Q(1-2m)/(1+2m)$. Use the scalar inequality proved below,
$$
 8w(a)\le1-\cos(2\pi a)-\tfrac1{12}\sin^2(2\pi a), \tag{1}
$$
strict for $0<a<1/2$. Consequently $z+T/12\le0$. For $-4\le z\le0$ we obtain $F\le z(z+4)\le0$. Equality requires all phases to be half-integral by strictness in (1), so $T=0$ and $z=0$. For $-16\le z<-4$, Cauchy gives $T\le16-z^2/16$ and $F\le(z+16)(15z+16)/16\le0$, with equality requiring $z=-16$. This proves the claim.

### Proof of (1)

Write $t=2a$ and $s=\sin(\pi t/2)$. The inequality is
$$
 (1+t)s^2(5+s^2)\ge12t^2.
$$
For $0<t\le1/10$ the cubic Taylor lower bound gives $s/t>1.56$, using $3.14<\pi<22/7$, so the inequality is strict. On $[0,1]$ one has $s\ge t(3-t^2)/2\ge t$. Indeed the difference from this cubic has strictly increasing third derivative, negative at zero and positive at one. Its second derivative starts at zero and ends positive, hence changes sign once from negative to positive in the interior. Its first derivative starts positive and ends at zero, hence changes sign once from positive to negative in the interior. The difference vanishes at both ends, proving the bound.

For $1/10\le t\le1$ it therefore suffices that
$$
 (1+t)(3-t^2)^2(5+t^2)-48
 =(1-t)(21t^2+42t-3-t^6-2t^5-t^4)\ge0.
$$
The second factor is positive since $t^6+2t^5+t^4\le4t^2$ and $42t>3$. This completes the proof of (1).

## Averaging over arbitrary frames

For frame $i$ write the copy as $b_i+U_iD_{16}$ with $U_i$ orthogonal. The nonconstant frequencies of $F$ are the dual vectors of length $1$ with coefficient $8$, and of length $\sqrt2$ with coefficient $1/2$. Indeed $D_{16}^*$ consists of integral vectors and all-half-odd vectors, the latter having length at least $2$. Thus these are two *complete* shells.

For each ordered pair $(i,j)$ average $F(U_i^T(y-b_i))$ over $y$ in copy $j$, using Haar probability on the closure of its residues modulo $U_i\mathbb Z^{16}$ after translating by $b_j$. An exponential of frequency $v$ contributes zero unless $v\in U_jD_{16}^*$, in which case its average is $\exp(2\pi\mathrm i v\cdot(b_j-b_i))$. Let $M_{ij}$ be this average. We have $M_{ii}=F(0)=512$ and $M_{ij}\le0$ for $i\ne j$ by the pointwise claim and continuity. For $k$ copies, summing over pairs gives
$$
 512k\ge\sum_{i,j} M_{ij}
 =16k^2+\sum_v f_v
 \left|\sum_{i:\,v\in U_iD_{16}^*}\exp(2\pi\mathrm i v\cdot b_i)\right|^2
 \ge16k^2,
$$
where $v$ ranges over the union of the two rotated shells and $f_v$ is its positive coefficient. This proves $k\le32$. At equality each off-diagonal average vanishes. Haar measure has full support on the closure, so the pointwise equality conditions hold at every site.

## Common frames and attainment

For common frames the doubled phases modulo two give 32 sign words of length 16 with distinct words orthogonal or antipodal. After identifying antipodes there are at most 16 mutually orthogonal directions, so all 16 occur with both signs. Conversely any such Hadamard matrix and its negative give a packing by taking half of the binary phase words as translations of $D_{16}$. Different words differ in 8 or 16 positions, giving squared separation at least two. For example take all affine functions on $\mathbb F_2^4$ evaluated at its 16 points. The resulting density is $32/2=16$ since each copy has covolume two.
