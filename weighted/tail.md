# An explicit bound in every dimension from 4096 onward

**Theorem.** For $n\ge4096$ and **every integer** $n/20\le k\le7n/100$, let $s$ be the largest zero of $P_k^{((n-1)/2,(n-3)/2)}$. Then the maximum upper occupied fraction of any congruent ball packing satisfies
$$
 \Delta_n \le 2\exp\!\left(-\frac{3.95n}{2(n-1)}\right)
 \left(\binom{n+k-1}{k}+\binom{n+k-2}{k-1}\right)
 \left(\frac{1-s}{2}\right)^{n/2}.
$$
Thus the factor relative to $B_{n,k}$ in the [logarithmic averaging proof](README.md) is strictly below $0.278$. One may minimize over the stated range, or simply choose $k=\lceil 0.061n\rceil$. This is an explicit finite inequality with no asymptotic error term. It complements the [individual certificates](certificates.csv) through dimension 4096.

## Uniform control at the Jacobi zero

Use the notation of the logarithmic averaging proof and the [Sturm estimate](../notes/jacobi-local.md#explicit-sturm-estimate-and-rate). Write $\lambda=k(k+n-1)$ and
$$
 C=4\lambda+2n-1,\qquad B_0=2n-4,\qquad A_0=4\lambda+n^2-2n.
$$
The positive zero $\xi$ of $C-B_0t-A_0 t^2$ satisfies $0.4<\xi<0.49$. Indeed
$$
 0.209<4\lambda/n^2\le0.2996,\qquad
 0<B_0/n^2<0.001,\qquad 1<A_0/n^2<1.3.
$$
These suffice for the lower bound. For the upper bound evaluate the quadratic divided by $n^2$ at $0.49$, keeping the common term $4\lambda(1-t^2)/n^2$. The value is at most
$$
 0.2996(1-0.49^2)+2/4096-(1-2/4096)0.49^2<0 .
$$
By the Sturm estimate
$$
 0<\xi-s<\left(\frac{27\pi^2}{0.4n^2}\right)^{1/3}<0.05,\qquad
 V<\frac{(27\pi^2)^{1/3}(2\cdot1.3\cdot0.49+0.001)^{2/3}}
 {12(1-0.49^2)^{4/3}}\,n^{4/3}< n^{4/3}.
$$
In particular $0.35<s<0.49$.

## Degree-independent moment tests

Take $T=16$, $D=3.95$, $N=n-1$, $h=16/N$, $E=e^h$. Condition (4) of the main proof holds since $0.51e^{-D/4095}>1/2$ and
$$
 \cosh h-1\le 128\cosh(16/4095)/N^2
 < 0.51(16-D)/N \le (1-s)(e^{(16-D)/N}-1).
$$
We have $s-cTE>0$, $s+cD<1$ and $LcD<2h$ by the bracket on $s$ and $Lc=(1+3s)/((1+s)N)$. The positive error coefficients in (6) satisfy
$$
 Q<1/4000,\qquad LcE^2<1/2400,\qquad Hc^2 E^3<0.0027.
$$
For the last bound use $H\le1.5n^{4/3}+1.1n$ and
$$
 Hc^2E^3\le(1.5/256+1.1/4096)(0.65\cdot4096/4095)^2 e^{48/4095}.
$$

Increase all three coefficients in (6) to the displayed upper bounds. The contributions multiplying them are nonnegative, and the resulting expression is still convex in $v$. With the same gamma moments as in §4 the integrated expression is less than $-3.66$ at $v=0$ and less than $-0.0069$ at $v=3.95$. This verifies the inequalities simultaneously for every stated $n,k$. Formula (2) completes the proof.

The constant inequalities and both moment tests are enclosed in [tail.py](tail.py). Run **python weighted/tail.py**. See the [output](tail.log).
