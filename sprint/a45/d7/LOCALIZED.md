# A 7D local gain of 1350 millionths

The density of any congruent ball packing in dimension seven is strictly below **0.316145255100659**. This uses the [Hesse certificate and external proof](README.md#certificate-attribution) and [the exterior fraction of 915 millionths](../../a39/README.md). Run from the repository root with assertions on

~~~sh
venv/bin/python sprint/a45/d7/localized_verify.py
~~~

The [replay](localized_verify.log) includes the complete set of additional numerical checks. The ingredients are the [uniform bound and radial tangent](README.md), [signed kernel argument](SIGNED.md), [first-shell pair price](PAIRS.md), [nested corrections](NESTED.md) and [overlap estimates](ENVELOPE.md). All volumes here use $M=10^6$ as scaling factor.

## Splitting by counts

Use the following exhaustive cases. As before $n_l$ counts neighbors in $I_l$, with $n_0\le144$, $n_1\le220$, $n_2\le414$ and nondecreasing counts.

| Case | Condition | Verified lower bound on local gain |
|---|---|---:|
| Low | $n_2\le131$ | $1383.58$ |
| High | $n_2\ge191$, or $n_2\ge186$ and $n_0\le70$ | $1389.78$ |
| Few in first shell | $132\le n_2\le185$ and $n_0\le70$ | $1380.50$ |
| Many in first shell | $132\le n_2\le190$ and $n_0\ge71$ | $1358.44$ |

The verifier strengthens the uniform triple test to
$$
 \tau_0\ge0.00108,\qquad \tau_s\ge0.00133\quad(s=1,2).
$$
For the low case, apply the tangent of slope $250$ in [linear.py](linear.py), giving the bound
$C_{250}-250n_2+0.00108\binom{n_2}3$.
For the high case use the nonnegativity of the original radial and angular sums and diagonal savings. The triple contribution alone is at least
$$
 0.00133\binom{n_2}3-0.00025\binom{n_0}3 .
$$
It suffices to check $(n_2,n_0)=(191,144)$ and $(186,70)$.

For the few case retain the entire [nested certificate](NESTED.md). Only the radial tangent changes, along with the restricted range of $n_0$. The separate minima of $F_l(n)-b_l n$ now occur at $70,145,146$.

## Extra localized matrices for the many case

Use the [nested proof](NESTED.md) with upper cutoff 190 instead of 185 for $n_2$, and the new [first-shell kernel](local0.json) and [whole-set kernel](local2.json) in the same normalization. The matrix endpoint tests for their radial terms use $[71,144]$ and $[132,190]$. In $\tau''_s$ use
$$
 \frac{M}{188}(224\gamma_2+30[s\le1]\gamma_1)
$$
as coefficient of $\sum_{u=x,y,z}(u-1/2)_+$. These changes follow from the revised counts. The first-shell pair correction still uses denominator 142. The $\alpha_s$ and tolerances from the nested proof are unchanged.

The new step uses the localized matrices of Hesse a second way. Let $V$ denote the seven-component localized feature column $V_*$, and let $C_j$ for $0\le j\le3$ be the four matrices in [localized.json](localized.json) divided by $10^{12}$. Here $M_j$ denotes Hesse's localized degree-$j$ matrix. We check
$$
 C_0\succ0,\qquad M M_j+C_j\succ0\quad(1\le j\le3).
$$
Define
$$
 A(x,y,z)=\sum_{j=0}^3 W_j(x,y,z)V(x)^\top C_j V(y),\qquad
 L(x,y,z)=\tfrac13\big(A(x,y,z)+A(y,z,x)+A(z,x,y)\big),
$$
using Hesse's transverse Gegenbauer kernel $W_j$ in six dimensions. Put
$$
 p(u)=A(u,u,1)/3
     =\tfrac13\sum_{j=0}^3(1-u^2)^j V(u)^\top C_j V(u).
$$
These names are local to this proof. At each anchor in $I_0$ sum $A$ over ordered pairs in $I_0$ excluding the anchor, allowing a repeated projected index. Sum over anchors and divide by six. This gives
$$
 Z=\sum_{\{i,j,k\}\subset I_0}L(x,y,z)
   +\sum_{\{i,j\}\subset I_0}p(u_{ij}).
$$
There are six orders of each triple and two choices of anchor when a projected index repeats. There is no single-index contribution. By the matrix tests, $Z$ may be added to $M Q_3$ without changing the degree-zero lower bound. Indeed, the new degree-zero term is nonnegative by itself, the changed higher-degree terms are nonnegative in combination with the corresponding original terms, and the two nested kernels act on different families from these localized matrices.

Add to the left side of the nested triple inequality
$$
 [s=0]\left(L(x,y,z)+\frac{p(x)+p(y)+p(z)}{n_0-2}\right).
$$
Summing gives exactly $Z$. Consequently the count functions $F_l$ of that proof, calculated from the two new nested kernels, have no further terms. The [verifier](localized_verify.py) checks the inequality at denominators $69$ and $142$, which suffice because the expression is affine in $1/(n_0-2)$. On each interval the localized features have degree at most three. Thus the repeated-index polynomial has degree at most 12 and the full test fits the same degree-12 tensor calculation.

The new radial tangents for the few and many cases are given explicitly in [localized_verify.py](localized_verify.py). The verifier applies the same exponential tail and Bernstein test, with the three slopes in each case priced against the three counts. For the many case the separate minima occur at $113,138,138$. The local gain exceeds 1350 in every case. The [same periodic assembly](README.md#4-assembly-and-density) with $0.001350$ added to the linear coefficient proves the stated endpoint.
