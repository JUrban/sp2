# Contact term in the modular inequality

A new candidate method for a much shorter cutoff, building on [the modular paper](../modular.pdf) and [the cutoff 32 proof](../local/argument.md). Work at minimum distance 2, ignoring long-range restrictions. The goal is a single-digit distance cutoff and then wider intervals. Numerical searches alone are not proofs.

## A modular pair with a contact reward

Keep $\Phi,\psi,a,b,c$ of the modular paper. Replace the first two by
\[
 \Phi_*=(1/10+ab/c^2)\Phi,\qquad
 \psi_*=(1/10+ab/c^2)\psi-1/(6abc).
\]
The two contour identities are unchanged. For $z=it$, $v=c/(a+b)\in(0,1)$, one has
\[
 \psi_*/\Phi=(1/(2v^2)-3/10)(\operatorname{atanh}v-v)-v/6
 =\sum_{m\ge2}\frac{2m-2}{5(2m+1)(2m+3)} v^{2m+1}.
\]
Thus $\psi_*>0$ and its transform at zero decays one exponential $e^{-3\pi/t}$ instead of $e^{-\pi/t}$, up to the factor $t^6$. At infinity subtract $[.1(\pi t-\log16-2)-1/6]/(16q)$ in the frequency formula. This has positive analytic continuation on $0<s<1$ and the remaining integrand is positive as well. For the latter only $\pi t>\log16+2+5/3$ needs checking. There the added term $(ab/c^2)\psi$ dominates $(1/(abc)-1/(16q))/6$ by the product bounds or direct estimates. The constant-frequency value is $4\pi(1+2/10)$ from the linear term in $t$, and $g_*(1)=\pi/40$. All other integer squared radii have double zeros as before.

On the physical side the vertical kernel is now negative. For $t$ small, with $U,V$ as in the modular paper at $-1/2+i/(4t)$, one has
\[
 -K_*=64 t^6\frac{(1/10)(-1)(V-U\alpha)+
 (U^2+V^2)(V-U\alpha)/(4V^2)-V/12}{V^2(U^2+V^2)} .
\]
This follows either by the $V$ transformation or by direct substitution after inversion of the contour. If $U\le0$ positivity is immediate. Otherwise with $z=V/U$ the bracket equals
\[
 U\frac{5+3z^2}{20z^2}\left(z-\arctan z-\frac{5z^3}{3(5+3z^2)}\right).
\]
The derivative of the parentheses is $4z^6/((1+z^2)(5+3z^2)^2)$. In particular the small-$t$ decay is bounded by a constant times $t^6e^{-3\pi/(4t)}$.

For $t$ large use $b=U+iV$ at $1/2+it$, $\alpha=\arg b$ and replace $V-U\alpha$ by $V+U(\pi-\alpha)$ and $64t^6$ by one. The leading term of $-K_*$ is $\pi e^{4\pi t}/16384$. Hence $f_*(2)=\pi/16384>0$. Normalize the pair by this contact value to obtain $F,G$. For $s>4$, $F(\sqrt s)$ has the sign of $\sin(\pi s/2)$ and magnitude at most a decreasing envelope of order $r^{-15/2}e^{-\sqrt3\pi r}$ at $r=\sqrt s$. By equality on Barnes–Wall we have $F(0)+4320=G(0)/16$. Use the explicit Barnes–Wall dual, or use the fact that its dual spectrum is supported on the zeros of the old $g$ outside zero.

## Contact counting

Assume all squared distances even up to distance at least four. Thus inner products among distinct contact vectors lie in $\{-4,-3,-2,-1,0,1,2\}$. With $t$ the inner product of length-two vectors use $P(t)=(t+4)^2 t(t^2-1)(t^2-4)$ whose coefficients in $P_j^{16}(t/4)$ through degree seven are strictly positive. Its ratio at the diagonal to the constant is 4320. For a center $x$ write $n_x$ for the number of contacts and $\delta_x=4320-n_x\ge0$. At equality no $-3$ occurs and all moments through degree seven are spherical. Also use $(t+3)t(t^2-1)(t^2-4)$ with nonnegative coefficients and values $5040,720$ at $4,-4$, zero at all other relevant values. Its constant coefficient is $4/3$. Thus the number of contact vectors without their opposite is at most $n_x\delta_x/540\le8\delta_x$.

## Propagating the distance condition

Take a non-even ordered pair $x,y$ of length $d\ge D$, with $\delta_x=0$. For a contact step $s$ at $x$ put $t=(y-x)\cdot s/d$. Use weights
\[
 w(t)=\frac{t^4(t^2-c)_+}{1-c}{\bf1}_{t>0},\quad 0<c<1 .
\]
Their sum is at least 360 by the fourth and sixth moments on the 2160 lines. If $x+2s$ is absent charge the unpaired step at $x+s$. Otherwise at least one of $x+js,y$, $j=1,2$, has non-even squared distance, by the second difference. Each such pair has at most 4320 preimages for each $j$, since $-s$ must be a contact at $x+js$. If $\sqrt c\ge4/D$, the lengths decrease. For the envelope $H(d)$ above the ratio $H(d)/H(|x+js-y|)$ is bounded by
\[
 e^{-j\sqrt3\pi(t-2j/D)}
\]
using concavity of the square root. A tighter bound uses that both radii are at least $D$ and keeps the factor from the negative power of $d$. Thus if the sum of the two maximum weighted ratios times $4320/360$ is $\rho<1$, the total $H$-cost of the non-even pairs is at most
\[
 \frac{1+8\max w/360}{1-\rho}
 \ \sup_x\sum_{|y-x|\ge D}H(|y-x|)\ \sum_z\delta_z.
\]
Use the annular packing estimate of the cutoff 32 argument. If the multiplier is less than one this proves sharpness by periodic Fourier summation. The same compactness argument as before may allow positive tolerance after replacing the discontinuous contact count by a continuous narrow weight and moving the small errors to the matching part of the proof.
## A polynomial that includes the incoming terms

Replace the threshold argument above by the following stronger calculation. It avoids any distinction between saturated and deficient sources. Try to take $D=4$ and $H(d)=A d^{-15/2}e^{-\pi\sqrt3d}$. Let $S$ sum $H$ over ordered pairs with non-even squared distance. At a given pair $x,y$ of length $d$ and a contact step $s$ at $x$ let $z=(y-x)\cdot s/d$. The possible predecessors with incoming step $-s$ have first points $x+js$, $j=1,2$. Set
\[
 u=1/d,\quad l_j=\sqrt{1-2jzu+4j^2u^2},\qquad
 t_j=(-z+4ju)/l_j .
\]
Thus $dl_j$ is the predecessor distance and $t_j$ is the argument of its forward weight. Look for an increasing nonnegative $W$ and a polynomial $P$ of degree seven with spherical mean close to one such that
\[
 W(z)-\sum_{j=1,2,\ l_j\ge4u}
 l_j^{-15/2} e^{-\pi\sqrt3(-2jz+4j^2u)/(1+l_j)} W(t_j)\ge P(z).
\]
The condition is local in $z,u$. If it holds, the sum of $H(d)P(z)$ over all bad pairs and their steps is bounded above by the charges where $x+2s$ is absent. Each corresponding step $-s$ at $x+s$ is unpaired. Its cost involves a single sum of $H(d) W(z)$ over $y$. This is the meaning of the objective of [the search](search.py) which minimizes the spherical mean of $W$. Search over $W=\sum c_i(z-a)_+^i$ with $c_i\ge0$. The finite samples play no role in the proof if one can verify the displayed inequality on the full rectangle.

To control each missing step, choose a nonnegative polynomial $T$ majorizing $W$ even after angular averaging. Require $\sum T_i P_i^{16}(z/2)P_i^{16}(v)\ge W(z)$ on $v\in[\sqrt{7/8},1]$ in the basis used above. For a center at radius $d$, every direction in its Blichfeldt ball makes an angle with cosine at least $\sqrt{1-2/d^2}$ with the original direction. On the half-ball toward the origin take the spherical average with this angle fixed. Thus $H(d)W(z)$ summed over possible partners is at most the ordinary annular estimate $\mathcal E$ times the spherical mean of $T$, by positivity and layer integration.

To control the left side take $R(t)=(t+3)(t+C)t(t^2-1)(t^2-4)$ with $C>4$, normalized by its spherical mean. Let $b_i$ be its positive Gegenbauer coefficients. For a contact cloud with $n=4320-\delta$ points, $U$ unpaired, write $M_i$ for the sum of its spherical feature vectors of degree $i$, normalized to unit lengths. Then
\[
 \sum_{i=1}^7 b_i\|M_i\|^2+540\frac{C-4}{C+3}U=n\delta.
\]
Write $P=\sum p_iP_i^{16}(z/2)$. The angular error from $p_0 n$ is a linear combination of the seven harmonic sums. Its square summed over partners with weights $H$ is bounded above by
\[
 \mathcal E\left(\sum_{i=1}^7\frac{p_i^2}{b_i h_i \lambda_i^2}\right)
 \left(\sum_i b_i\|M_i\|^2\right),
\]
where $h_i$ is the dimension of harmonic polynomials and $\lambda_i=\min P_i^{16}(v)$ on $[\sqrt{7/8},1]$. Indeed average each square separately on the same inward half-balls by Jensen, and apply Cauchy--Schwarz to the sum of weighted norms. One final Cauchy--Schwarz over the bad pairs gives an error proportional to $\sqrt{S}$, with coefficient controlled by the unused part of the unpaired budget. This is a more favorable estimate than taking a maximum over angular errors. The desired conclusion is $S<\sum\delta$ when the latter is positive.
