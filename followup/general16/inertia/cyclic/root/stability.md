# A pair statistic for additive structure

Let $K$ be the cyclic kernel with one negative direction and $p=-K(\cdot,0)$. For a finite two-separated set use its rooted counting measures $\gamma_i$ and put $\Gamma=\mathbb E_i\gamma_i$. No rotation averaging. Set
$$
A=\Gamma(p),\qquad D=-K(\Gamma,\Gamma).
$$

**Target.** $D\ge0$, with equality on every lattice. If $A$ is bounded below, the fraction of sites differing from one common lattice within any prescribed radius and tolerance is $O(D)$. This should give $16\rho\le1+C D$ for limiting autocorrelations by the [varying-lattice theorem](../../../forces/heat/README.md). Work with the whole nonradial autocorrelation.

* For any signed $v$ with $v(p)=0$, apply the positive Gaussian estimate to $v-v(g)\delta_0$, $g(x)=e^{-\alpha |x|^2}$. The value of $K(v,v)$ is unchanged. For $b$ in [the plan](plan.md) with $\mu=\Gamma$, the positive kernel $R=K+pb+bp$ therefore controls, modulo the origin, the Mehler norm after removing the scale in the $p$ direction. $P_i=\gamma_i(p)$ and $b_i=\gamma_i(b)$ are bounded. The mean $J=\mathbb E R(\gamma_i,\gamma_i)=2\mathbb E P_i b_i$ is nonnegative, by cyclicity. The mean of $b_i$ is $\epsilon=D/(2A)$.
* The Mehler kernel is a Gaussian translation kernel times a Gaussian in each separate variable. Minorize the translation kernel by a compactly supported kernel $\psi$ near zero with a strict quadratic maximum there. Take Fourier transform $(M-|\xi|^2)|\widehat\omega(\xi)|^2$ times a small constant, with $\omega$ supported in a ball of radius $1/4$ and $M$ large. This yields a uniform lower bound for the squared Mehler norm of a difference of two stars against matching by displacements less than one. In particular for $P_i,P_j$ bounded below, comparison of the two stars scaled by $P_i,P_j$ gives $|P_i-P_j|^2\ll R(\gamma_i,\gamma_i)+R(\gamma_j,\gamma_j)$ by inspecting even one short vector.
* If $P_i$ is sufficiently small, $b_i\ge1/2$ by decay. Give these sites a fixed small downward perturbation of their weights. Copositivity bounds their fraction by $O(\epsilon)$. Thus $\operatorname{Var}P_i\ll J+\epsilon$.
* Perturb instead by $-\theta(P_i-A)$ with small fixed $\theta>0$. Copositivity and a uniform row sum bound on $|b|$ give $\theta J\le\epsilon(1+2\theta A)+O(\theta^2(J+\epsilon))$. Absorb to get $J=O(\epsilon)$. This linear bound is important.
* At $D=0$ in a limit of finite sets, every star is the same. Rerooting forces an additive subgroup. Use compactness once to get a common packing lattice near a reference star at prescribed resolution, and the matching bound for $O(D)$ exceptions. Seek explicit constants using rerooting on bounded balls. No arithmetic assumption on the initial set.
