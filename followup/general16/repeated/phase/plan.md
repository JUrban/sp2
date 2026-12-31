# A sharp four-site limit for global phases

December 31 08:19 UTC. [The finite Fourier matrix argument](../index/index.pdf) suggested an estimate without any lattice. This note records the argument to test next.

## For arbitrary separated sets

For sites $x,y$ in a ball of radius $R$ of volume $V$ put $E_t(x,y)=\exp(\pi i t|x-y|^2)$. In dimension $d$ for each fixed $t>0$,
$$
     \|E_t\|\le t^{d/2} V+o(V)
$$
in operator norm. Remove diagonal phases to get the Fourier matrix with frequencies $t y$. Translate the ball to the origin. Choose two smooth cutoffs between zero and one supported within the $(1+2\epsilon)$ dilate of the unit ball, one equal to one on the unit ball, the second on the $(1+\epsilon)$ dilate. For coefficients of unit norm, multiply the sum of exponentials in the physical variable by the first cutoff at scale $R$. Its squared $L^2$ norm is at most $(1+2\epsilon)^dV+o(V)$ by integrating squares, using separation to bound all off-diagonal terms by rapid Fourier decay. Multiply the sum with the second set of coefficients in the frequency variable by the second cutoff at scale $tR$, obtaining the same bound times $t^d$. Pair the first sum transformed with the second by Plancherel. The first transform is supported up to rapid tails near the sites in the frequency ball. Removing the second cutoff therefore costs $o(V)$ even with the two sums of absolute coefficients. The resulting pairing is exactly the desired matrix sum by inversion.

At $t=1/2$ in dimension sixteen, for $N$ sites in the ball define
$$
   \Gamma=N^{-4}\sum_{x,x',y,y'}\cos(\pi(x-x')\cdot(y-y')) .
$$
This is $\operatorname{tr}((E_t E_t^*)^2)/N^4$, nonnegative and at most $\|E_t\|^2/N^2$. Thus **for all packings** along balls approaching density $\rho>0$, $\limsup\Gamma\le1/(256\rho)^2$. If the limsup is at least $1/256$ this recovers the sharp bound. It is attained at Barnes–Wall. A random background need not meet that hypothesis. An alternative test is whether the operator norm itself is at least $N/16$ asymptotically. The argument does not use a particular value of the minimum separation, so further geometry is essential.

## Periodic equality

Use a general $t$ in the definition of $\Gamma$, with $2\pi t$ instead of $\pi$. Write $X=A+L$ with $L$ the **full** lattice of periods, $A$ representatives of distinct sites modulo $L$, $n=|A|$. Put $K=t^{-1}L^*$ and $B=K\cap L$. If $K,L$ are incommensurable there are $\lambda,\mu\in L$ with $t\lambda\cdot\mu$ irrational. Average over finitely many shifts of one site by multiples of $\lambda$ and use Cauchy. The phase along the other difference is uniform by the irrational frequency. Let the number of shifts grow. This gives limit zero.

Otherwise, for $w\in K$ let $N(w)$ be the number of sites of $A$ still in $A$ modulo periods after translating by $w$, and $F(w)=\sum_{a\in A}\exp(2\pi i t w\cdot a)$. The expected identity is
$$
   \Gamma_\infty=\frac{[K:B]}{n^4[L:B]}
        \mathop{\rm mean}_{w\in K} N(w)|F(w)|^2
       \le t^d/\rho^2.
$$
To justify the double average first split lattice variables into classes mod $B$. In each class $tB\cdot L$ is integral, so averaging over the last two site variables tests exactly whether the first difference belongs to $K$. Sum over the classes. The mean of $|F|^2$ over $K$ is $n$ by character orthogonality. Equality requires every $w$ with $F(w)\ne0$ to be a period, since the nonnegative defect is a finite trigonometric expression and a positive value gives positive mean. Visible frequencies generate $L^*$ by Fourier uniqueness, hence equality is equivalent to $K\subset L$. For full $L$ an effective gap is also possible. Only $B$ gives $N(w)=n$. The energy over $B$ is a sum of squares of populations of classes of $A$ modulo $K+L$. No more than $[K:B]$ sites occur in one class, and at least one class is incomplete if $K\not\subset L$.

## Next sharp test

At $t=1/2$ equality means $2L^*\subset L$, equivalently the lattice $C=\sqrt2 L^*$ is integral. Then $m(C^*)\ge2$ by separation and $L=\sqrt2 C^*$, with $\operatorname{covol}L\le256$. At Barnes–Wall density this allows at most 16 sites per period. The [even integral case](../../dual/dual.pdf) is settled by the embedding theorem. Can the odd case also be settled? Test odd unimodular lattices with minimum two and look for a replacement for the theta argument using the second cusp. This would give sharpness under an intrinsic extremality condition on the four-site moment. An additional goal is stability in the periodic test as the period grows, without assuming the extremal moment.
