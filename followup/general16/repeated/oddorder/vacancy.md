# Cost of one exterior point

This is the high-density part of the [odd-order plan](plan.md). Let $L$ be even unimodular of rank sixteen, $y$ of odd order $k>1$ modulo $L$. A two-separated set $X\subset L$ must have all the values $\theta_z=\pi|z-y|^2/2$ for $z\in X$ in one closed semicircle bounded by the real axis (phases taken modulo $2\pi$). Then

$$256\overline\rho(X)<15.7.$$

The point $y$ need not be two-separated from $X$. Write $F=256\overline\rho(X)=16-\delta$. Use large balls approaching this upper density, ignoring bounded boundary strips. A vacancy has $m$ occupied root neighbors, of which $b$ have no opposite partner. As in [thirds](../three/thirds.pdf),
$32-m\ge b/3$. The deficit $32-m$ at vacant points, zero at occupied ones, averages $2\delta$ over $L$, since each occupied site accounts for 480 neighbors and 32 at itself. For a root $r$ put $t_r=\mathrm{dist}(r\cdot y,\mathbb Z)$. Along steps $2r$ the phases move by a fixed angle of magnitude $2\pi t_r<\pi$ modulo $2\pi$. For $t>0$ put
$d(t)=1/(1+\lfloor1/(2t)\rfloor)$, and $d(0)=0$.
A run of occupied steps has length at most $1/d(t_r)$ when $t_r>0$. Each end contributes a missing opposite to the count for the corresponding oriented root step, so
$$
\sum_r t_r\le\sum_r d(t_r)\le 1536\delta/F.
$$
Assume $\delta\le0.3$. The last bound is less than $29.36$.

For $D_{16}^+$ write $d_i$ for the distance of each coordinate of $y$ from an integer. Simultaneously translate by the all-half vector if necessary to make $s=\sum d_i\le4$. The two distances from integers of the sum and difference at positions $i,j$ add to at least $d_i+d_j-4d_id_j$, by splitting at $d_i+d_j=1/2$. Thus $\sum t_r\ge30s-15s^2/4$, so $s<1.5$. Take a half-integral vacancy $z$ with $\sin\theta_z\ne0$. Opposite pairs on axes $r$ require $\cos(\pi (z-y)\cdot r)$ all of the same sign, by summing the sines of the two phases. These cosines cannot vanish by odd order. Both axes on a support $i,j$ can occur only if $d_i+d_j>1/2$, since for smaller sum the two cosines have opposite sign (and equality would give a zero). Distinct supports of paired axes are disjoint by orthogonality. At most two can be doubled, hence there are at most ten paired axes. The remaining $16-a$ dimensions after $a$ axes support at most $3(16-a)/2$ unpaired neighbors by the negative-product components. This gives deficit at least three. Half-integrality and the $k$ equally spaced phases modulo $\pi$ are independent by coprimality. Thus $2\delta\ge3((1-1/k)/2-1/16)>0.6$, a contradiction.

For $E_8\oplus E_8$, use a factor with $\sum d(t_r)<14.68$. Translate in this factor so that the component $h$ of $y$ is closest to zero, hence $|h\cdot r|\le1$. With $a=|h|^2$ the sums of second, fourth and sixth powers of $h\cdot r$ over these roots are $60a,36a^2,30a^3$ by the explicit signed-coordinate description. On $[0,1]$,
$$\mathrm{dist}(x,\mathbb Z)\ge x^2(1-x^2)(3-5x^2)$$
since $x(3-5x^2)\le2/\sqrt5$ and $x^2(1+x)(3-5x^2)\le9/10$. Hence $a(180-288a+150a^2)<14.68$, so $a<1/8$ (increasing to $0.36$ on this range, quadratic factor always above 41). Thus all $t_r=|r\cdot h|<1/2$ in this factor. Hölder gives $\sum t_r\ge\sqrt{6000a}$. The largest projection is at most $\sqrt{2a}\le14.68/\sqrt{3000}<0.27$. Now $d(t)\ge4t/3$ for $0\le t\le0.27$, so the maximum falls below $2/9$. Here $d(t)\ge3t/2$ so the maximum is below $0.18$.

Take a vacancy $z$ with $\sin\theta_z$ strictly of the allowed sign and first component in a root class $v\bmod2E_8$. Here $v$ is a root. For a paired axis $r$ in this factor, summing the two sines forces $v\cdot r$ odd. This applies to every incident root in this factor if $u_z=(\theta_z/\pi)\bmod1$ lies in $[0.18,0.82]$ or if $h=0$. Indeed the phase changes by $\pi(1+z\cdot r-h\cdot r)$. Among pairwise nonacute roots, at most eight have odd product with $v$. Their squared products sum to at most $4|v|^2=8$, since the Gram matrix is $2I-A$ with $A$ symmetric nonnegative of spectral radius at most two. Therefore the vacancy has deficit at least two (at most four paired axes in this factor) and in the stronger case at least eight.

Each nonzero layer $u_z$ has at least a fraction
$(120/256)(15/32)=225/1024$ with the required root class and phase sign. Indeed fix a residue modulo $kL$ and vary $z$ by $kw$, $w$ taken modulo $2L$. Root pairs give distinct classes. With the first coordinate in the product fixed, the sign varies by a nonsingular quadratic form plus a linear form in the second coordinate, giving either count at least 120 out of 256 by character orthogonality. If $k=3,5$ then $h=0$ by the projection bound, and
$2\delta\ge8((225/1024)(2/3)-1/16)>0.6$.
Otherwise at least $6/7$ of the layers are nonzero and at least $5/9$ are in the indicated interval by $\lfloor0.64k\rfloor/k$ (check $7,9,11$ separately). Hence
$$
2\delta\ge(225/1024)(2\cdot6/7+6\cdot5/9)-8/16>0.6 .
$$
This completes the proof.
