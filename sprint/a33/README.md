# Independent check of the five-point packet estimate

I found **no gap** in [the five-point proof](../a14/duplicate.md) at 22e1ce7, the finite addition at a102e12, or the use of this packet input in [the localized application](../lead/exponent/five.md) at 17e88a0. This review covers the analytic and arithmetic packet inputs, the finite spherical estimate and the numerical substitution into the contour results. It takes the contour theorems themselves as inputs. [A modification using Gaussian averaging](noise.md) lowers the threshold further.

## Analytic checks

Write $m=n/2$, possibly half-integral. The joint real normalization bounds the Gaussian on every subset by restriction. Positive definiteness on a union with a translated copy gives the translated bound by Cauchy–Schwarz. This works even for translations giving coincident sites. For $D=b/a$ and $a^2+b^2=1$ the packet parameters satisfy $D+\ell=1/a$, $\ell(1+b)=a$. In the mixed $H,F$ integral the Gaussian width is $1/(2a)$ and the center is $b(X_i-X_k)$. Its phase therefore gives the difference of the two squared distances to the $F$ site, and the real factors combine by the parallelogram identity. For two packets in $H$ one gets width $D$, center $B$, and frequency difference $A$ in the five-point notation. Thus the modulus of their inner product, including coefficients and omitting weights, is exactly $D^{-m}e^{-mE}$ with $h=(D+\ell)/4$. The scaled norm in $E$ is essential.

In the short region, after replacing $K_{t/2}(P)K_{t/2}(Q)$ by the arithmetic mean, the two sums agree by exchanging rows. Fixing $i,j$ makes both row and column estimates instances of the arbitrary-center radial estimate. The two remaining operators at $t,\ell$ cost at most $2t^{-m}$ and $2\ell^{-m}$ respectively, hence the factor 8. With no truncation the translated comparison costs $2\min(1,C)^{-m}$ in place of 2. In the $J$ tail the parameter changes decrease $E$ by $sJ$ and increase $C$ by $s(t^2+\ell^2)/4$. This sign is favorable. The other tail decreases $C$ by $.2$ and $E$ by $.2|G|^2$.

Let $v=rq_l$, so $q_i=m_i+v$. For two conditionally independent copies of $l$, the expected square of $m_i+v+v'$ is
$$
 \mathbb E\left[2|q_i|^2-|m_i|^2\right]+2|\mathbb E v|^2.
$$
This confirms the lower bound with the conditional weights, including on the diagonal $l=l'$. The two flips change the signs on the three modes as distinct characters, so the corner selection works with repeated indices. The probability claimed follows even with the weaker denominator $20^2$, since $.0007\cdot1.8^2>10^{-6}\cdot20^2$. The new $i$ coefficient is $\beta=\kappa+C^2/\kappa$, and the radial cost $(h^2/\beta)^m$ precisely cancels the extra factor from the product of the two determinants.

For a second computation of the forms set $X_k=0$, $x=X_j-X_i$, $y=X_i$. Then
$$
 M=t|x|^2+\ell|y|^2-\frac{|tx-\ell y|^2}{4\kappa},\qquad
 q_l/\kappa=X_l-(1-t/(2\kappa))X_j+rX_i .
$$
This follows by completing the square in $G$. In particular $0<M\preceq I$ in the difference coordinates of $(j,i,k)$, and $\det M=t\ell h/\kappa$. For the other residual form [the replay](check.py) sets $X_k=0$ and substitutes $X_j=u+v+w$, $X_l=v+w$, $X_{l'}=w$. It eliminates $X_i$ from $M+(|q_l|^2+|q'_{l'}|^2)/\kappa$ directly by subtracting a square. Polarization and three leading determinants verify $I-S>0$. This computation is independent of the original matrix assembly and successive pivot code. The determinant for the residual form is $t\ell h\kappa/\beta$, by adjoining $l,l'$ to $M$ and eliminating $i$. The changes of coordinates have determinant of modulus one. In the path estimate, Gaussian completion uses the **ordinary** differences because $m|z|^2=\pi\|z\|^2$. The $n$ copies of the integral with precision $I-R^2=S$ give the claimed power $-n/2$ of the determinant. All estimates apply to odd as well as even $n$.

## Finite spherical bound

I checked [the finite radial argument](../a15/radial.md), including the [Sturm estimate](../../notes/jacobi-local.md#explicit-sturm-estimate-and-rate) and [polynomial positivity](../../weighted/README.md#1-spherical-polynomial-and-averaging-inequality). In dimension $N=2m+1$ the Jacobi parameters give
$(1-z^2)K''-(1+Nz)K'+k(k+N-1)K=0$.
Eliminating the first derivative gives the numerator $Q$ cited in the radial argument. The largest root $s$ is positive by degree-two interlacing. At that root $Q(s)=12(1-s^2)^2 S_2+6N(1-s^2)+12s(1+Ns)>0$, by taking two derivatives of the factored polynomial in the equation and its derivative. On the first two thirds of the interval from $s$ to the positive zero $\xi$ of $Q$, the transformed coefficient is at least $(\xi-s)(A_0\xi+B_0)/12$. The sine comparison thus gives $(\xi-s)^3<27\pi^2/(A_0\xi+B_0)$.

With $a=10^{-9}$, $k=\lceil N(u+a)\rceil$, $0\le c\le.93$, the extra $a$ forces $Q(c)>N^2a/2$ by $4(1-c^2)>.54$. Also $k<N$ gives $|Q'|<20N^2$ on $[0,1]$. Thus $\xi-c>a/50$, and $A_0>N^2/2$ gives $\xi-s<a/50$. The endpoint kernel has positive Gegenbauer coefficients, and its quotient by $z-s$ is a positive multiple of the lower degree reproducing kernel at $s$ in the modified measure. Interlacing gives positive coefficients in that kernel's Jacobi basis, hence nonnegative Gegenbauer coefficients for the quotient. Their product vanishes or is negative on all off-diagonal entries and has constant coefficient $p(1)$. The upper bound on the code size follows even when $s\ge1/2$. For the last entropy step, $k/N\le u+2a$ and concavity imply
$$
 \frac{\log M_{N,k}}m-2H(u)\le
 (2+1/m)H(2a)+\frac{H(.87)+\log 2}{m}<10^{-7}.
$$
The hemisphere lift is injective and only increases chord distances before rescaling by the ball radius. The largest value of $c$ needed for $L\le4$ is at most $1-.3183/4<.93$.

## Finite transfer and replay

At $m\ge10^{24}$ the 22 short and 590 long radial intervals, with the $10^{-7}$ error on each, imply both inequalities (2) of the five-point proof. The shifted tail follows by applying the real operator at $.75/2$ to the Gaussian vector at this same scale and expanding the exponential of the mixed inner product to first order. Its linear term is a squared norm after summation. The unrestricted tails cost at most $8e^{-m(2+\log .7)}$ and $8e^{-.001m}$ respectively, and the remaining term costs $4000\sqrt{32}e^{-.00005m}$. The sum of the three costs is less than one. The bound 10 is therefore conservative.

On a dyadic class, replacing the four weights by the fourth power of the class supremum costs at most $16\|u_I\|_4^4/|I|$. Thus the squared $H$ norm has coefficient 160, giving a two-class constant at most $320^{1/4}\sqrt2<7$. Summation over $\le40m+3$ neighboring shifts, the shifted Gaussian estimate for the far classes, and the diagonal give the $m^2$ packet bound at every claimed dimension. The same argument applies beyond $4.237$ by the two-copy bound. For the slit, the derivative numerator of $x$ is $1-(\pi/2+2\pi Y^2)e^{-\pi Y}+e^{-2\pi Y}$. Its subtracted term is decreasing here. Substitution of $Y_0=3.9541$ checks all three quoted versions. In particular the [localized theorem](../lead/exponent/finite.md#variable-slit-and-alternative-envelope) gives gains above $2.29\cdot10^{-11}$ at $n=2\cdot10^{24}$ and $2.3377\cdot10^{-11}$ at $n=10^{27}$. These persist by monotonicity of the correction in $\tau=mb^2$.

I ran the original script with assertions enabled and reproduced its 22, 590 and 284 cells. My [independent script](check.py) uses 144-bit Arb, exact rational subdivision endpoints, the entropy in terms of $\sqrt{1-c^2}$, and the path formulas above. Its first run uses 1913 parameter intervals. The remaining two runs certify [the extension](noise.md). See [the output](replay.log). To run both from the repository root use

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 10 venv/bin/python sprint/a14/duplicate.py
taskset -c 10 venv/bin/python sprint/a33/check.py
```

## Subsequent developments

I also checked the correlation formula of [Astra 14](../a14/correlate.md) against [my independent calculation](noise.md). With $d=1/(1+\rho)$, the averaging parameter in my calculation is $a=\kappa\rho/(1-\rho)$ and $c_*=1/(1-\rho^2)$, giving exactly the two coefficients of the mean and difference modes in that proof. I found no issue. I replayed [the one-row modification](../a14/one_row.md), obtaining 7 and 4462 shells and 52 parameter intervals. Its edge and dimension estimates apply also at the new upper endpoints because $i\le\lfloor\alpha N\rfloor-1$ on every edge, $\alpha<.25$ and the tangent degree is unchanged. The core five-point files had no later changes through the review.

The [sheared-packet argument](shear.md) gives ratio 3 and a finite $1.1523\cdot10^{-10}$ bit gain without a spherical count. For separated sets the [four-point argument](radial.md) further gives ratio $2.40058$ and extends to complex parameters of modulus between 1 and $D$. The second ratio is a packet result here, pending a contour extension to its full range of heights.
