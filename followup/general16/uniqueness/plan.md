# Can a sharp scalar Fourier argument use only local counts?

28 December 2026, 10:34 UTC. A broader test after the [four-center obstruction](../edge/README.md).

Let $L$ be the Barnes–Wall lattice in dimension 16 at separation two. Fix $R$ arbitrarily large but finite. For any radial Schwartz function $f$ with $\widehat f\ge0$, $\widehat f(0)>0$, and $f(x)\le0$ for $|x|>R$, consider

$$
 \frac{\sum_{x\in L,\ |x|\le R} f(x)}{\widehat f(0)} .
$$

Poisson shows that this is at least $1/16$. **Conjectured obstruction at the start of this calculation**. The infimum is strictly greater than $1/16$ for every fixed $R$. This would rule out even an arbitrarily strong local proof of an average weighted-neighbor inequality as the only supplement to a positive scalar Fourier comparison with this cutoff. It would leave room for geometric volume inequalities, terms depending on distant configurations, a radius growing with the desired accuracy, or a matrix of Fourier comparisons involving additional distributions.

## Argument to audit

1. Equality forces zeros on both sides by Poisson. On the physical side all sufficiently large squared lengths $2n$ occur. In the reciprocal lattice every integer squared length at least two occurs. Exhibit representatives using a four-square decomposition on free coordinates. By the signs the tail zeros are double. Dilation makes the common spacing in squared radii $\sqrt2$.
2. Prove a uniqueness theorem for double zeros. Adapt the localization and growth arguments in [Kulikov, Nazarov and Sodin, Sections 3 and 5](https://arxiv.org/abs/2306.14013). On a unit interval clamped at both ends, the squared second derivative norm is at least $(9/2)\pi^4$ times the squared norm. Sine series and Cauchy–Schwarz on the odd terms give this. On rays use the weight $r^{15}$ with relative loss tending to zero. Pass to the squared Hessian norm of a localized product and use Plancherel. The gain over one in the fourth-moment estimate is possible since $9/2>(\sqrt2)^4$.
3. For $L^1$ radial pairs on both sides start with a finite fourth weighted square integral, from decay of the spherical transform and integrability. This gives two square-integrable derivatives. Use convex powers with a tangent extension beyond a variable cutoff to prove all moments finite. For high moments use a compactly supported window of radius $O(\sqrt k)$ with Fourier moment root $O(\sqrt k)$, integrate its translates, apply Minkowski on the two sides. There is gain in both directions. This implies Gaussian decay.
4. For the analytic step divide the function of squared radius by $\sin^2(\pi z/\sqrt2)$ outside a disk in the right half-plane. With decay rate $b$ for the transform in the convention $\exp(-\pi b r^2)$, the boundary rays at angle $\theta$ give decay rate $(2/\sqrt2)\tan\theta-(\sec\theta-1)/(2b)$. Choosing $\tan\theta=4b/\sqrt2$ at least doubles the rate. Reverse and iterate. This contradicts nonvanishing.
5. For strict separation normalize by $f(0)=1$. Positive definiteness bounds $|f|$ by one. The sign of the physical tail and $\int f>0$ bound its $L^1$ norm uniformly at fixed $R$, and $\|\widehat f\|_1=1$. Compactness off the origin follows by angular averaging. Any near-sharp sequence would limit to the vanishing pair by the uniqueness theorem, since the nonnegative errors at every single prescribed radius go to zero. Yet the integral of $f$ cannot stay positive in this limit and the numerator tends to one.
6. If this succeeds, turn strict separation into a dual statement. Can the exact local autocorrelation of Barnes–Wall on any given bounded ball be extended to a nonnegative radial tempered measure with positive Fourier transform and strictly too much mass at zero in frequency? Investigate both extension and limits, avoiding any claim of realizability.
