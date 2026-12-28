# Can just one arc at infinity force crystals?

Idea at 04:00 UTC on December 28. Goal in any dimension, first take $\alpha=1/2$ by scaling. Let $X$ be uniformly separated. Suppose the limiting set of residues $\alpha|\xi|^2$ modulo one of the distributional support of $\widehat\mu_X$ as $|\xi|\to\infty$ is a proper subset of the circle. Aim to show $X$ is a finite union of translated full-rank lattices, each with a rational Gram matrix in these scaled coordinates. Different grids need not have common periods. The special half-circle in the [alternating interval proof](../intervals/intervals.pdf) still gives a sharper conclusion and density in dimension sixteen. The new target is an arithmetic reduction under a very weak condition. No general density implication from an arbitrary arc is yet known.

## 1. Amplitudes at points and small doubling

Use the linear Fresnel identity from the alternating interval proof. A bounded-frequency exception is harmless since the test Gaussian has height one and its Fourier transform tends to zero locally in every derivative. Allow the dimension-dependent unit scalar in the convolution formula. On any countable group $G$ of arguments and any translate, get a representation of the indicator as
\[
  f(x)=\sum_{n\ne0}\exp(\pi i|x|^2/n)\widehat\nu_n(x),\qquad
  \sum_n(1+|n|)^b\|\nu_n\|<\infty
\]
for every $b$. Also on the entire point set one of finitely many quadratic Fourier means is large at each point. For one large coefficient common to a positive fraction of any finite subset $Y$, the Gram argument implies a positive fraction of ordered pairs in that part have large ordinary Fourier mean at $(x-y)/n$. At most $O(R^d)$ such frequencies can be in a ball of radius $R$, by a uniform local square-sum bound from separation, using that the Gaussian mean samples an actual separated set. Pass to a common subsequence for all relevant means on the countable set of differences.

Thus if $|Y|\gg R^d$ in a radius $R$ ball, there is $B\subset Y$ of size $\gg R^d$ with $|B-B|\ll |B|$ by the Balog–Szemerédi–Gowers theorem. By the addition estimates of Plünnecke and Ruzsa, every fixed iterated sum and difference set has size $O(R^d)$. It even has $O_j((1+t)^d)$ elements in any ball of radius $t\ge0$. Add disjoint copies translated by a $3t$-separated subset of $B$ of size at least $c R^d/(1+t)^d$ and use the estimate for one further sum.

## 2. Passing to marked configurations

Take an invariant probability law on packings with this spectral gap, with translation-equivariant marks. If marked points have positive intensity, first select a sample with positive upper density of marks whose translation averages converge to the invariant law of an ergodic component. In the application a mark at $x$ means that $x$ lies on no almost-full rational grid in that configuration. These marks are measurable, since every vector of any almost-full grid is a difference of two points of the packing. Work in a closed alphabet of colors and use the pointwise ergodic theorem or expected limits over boxes. Alternatively start with expected translates and select a measurable finite subset $B$ on samples with many marks. Keep the original colored marginal on taking a limit, by choosing the empty subset on other samples.

Add a new color for $B$, average over translations on a box of size comparable to $R$ and pass to a weak limit as $R$ tends to infinity. The new color has positive intensity. The local bounds on finite sums and differences pass to the limit because a finite list of distinct sums in a ball persists in a slightly larger ball. Obtain a configuration with a positive upper density subset of marked points $B$ satisfying these bounds simultaneously.

## 3. Geometry of this subset

$W=B-B$ is relatively dense. Thicken $B$ by a fixed small ball, yielding positive upper volume density by separation. A maximal family of disjoint translates of this thickened set is finite since any fixed finite subfamily has additive density along the same sequence of balls. The difference set of the thickened set together with these finitely many offsets covers space.

Once relative density holds, $W$ is a Meyer set by the local bounds including $W-W$. The group $G=\langle W\rangle$ has finite rank since a chain of bounded jumps uses a finite list of differences. Write $M:\mathbb R^r\to\mathbb R^d$ for the physical map on integer coordinates, and let $A(w)$ be the coordinates of $w\in W$. Extend to a nearest-point map on physical space. It has bounded additive defect since $3W$ has only finitely many points in each fixed ball. The dyadic limit produces a real linear $L$ with $ML=I$ and $A(w)-Lw$ bounded. Write $\beta=I-LM$ with image the kernel of $M$. In these coordinates $B$, translated by one point, lies in the strip $|\beta g|\le C$, $g\in\mathbb Z^r$.

## 4. Removing diffuse contributions on the strip

Restrict the amplitude identity to this copy of $\mathbb Z^r$. In the dual torus split each finite measure into its part supported on countably many cosets of the image of $\beta^*$ and a part diffuse on every such coset. The former has precompact character orbit along the strip by subselection of $\beta g$ and the countably many phases. The Fourier coefficients of the latter have negligible mean square on the strip by Gaussian summation with weights
\[
       R^{-d}\exp(-\pi|Mg|^2/R^2-\pi|\beta g|^2).
\]
Indeed Poisson gives a uniformly bounded sum against each character, tending to zero off the image of $\beta^*$ by dominated convergence on the dual lattice. Integrate over two copies of the diffuse part.

Translate by a sequence of members of $B$ chosen to make all diffuse terms tend weakly to zero at every fixed shift. The limit on $G$ is a separated indicator containing zero represented by chirped Fourier coefficients with precompact character orbit along $W$. Translation adds characters and constant phases, which preserve this property. No preservation of the spectral gap is needed in this discrete limit.

## 5. The period step

For any such indicator $f$ let $d_\nu(h)$ be the sum of the $L^1(|\nu_n|)$ distances of the characters at $h$ to the constant one. Whenever $h_j$ tends to zero in this pseudometric and $f(x_j)=1$, extract a subsequence giving limits of the scalar coefficients at $x_j$ and the phases of $|Mh_j|^2/(2n)$ and $(Mx_j\cdot Mh_j)/n$ modulo one for every $n$. On shifts $x_j+kh_j$ the limit is a zero-one series in $k$ of these quadratic phases, with summable coefficients and value one at zero. If either phase at $n=1$ is irrational, every summand has zero mean by Weyl, whereas simultaneous polynomial recurrence gives a positive density of values one. Hence both limits are rational.

The compact family of possible limits is closed under $(u,v)\mapsto(k^2u,kv)$ for all integers $k$. Such a subset of rational pairs has bounded denominators. Otherwise the linear cycles or the quadratic cycles have a subsequence of uniform limiting distributions on the circle. This can be seen by the elementary Gauss sum bound. Consequently there is a fixed $P$ killing all leading phases at $k=P$, since only finitely many $n$ are needed to bound the tail by $1/4$. Thus $P h$ is a period of $f$ whenever $d_\nu(h)$ is sufficiently small, using both signs of $h$. Precompactness on $W$ covers $W$ by finitely many translates of a subgroup whose multiple by $P$ consists of periods. Physical separation makes this subgroup discrete. Hence $W$ and $B$ lie in a discrete grid, which must have full rank. One can conclude $G$ itself is discrete by taking the finite-index kernel of $\beta$ once a positive density coset is in the strip.

## 6. Recovering all centers

A full physical lattice with a positive upper density intersection with $X$ has rational Gram matrix by ordinary Weyl averaging of the chirped Fourier–Stieltjes identity. On a rational grid all the quadratic phases have finite periods with polynomial cost in $|n|$, so Cohen's theorem gives the intersection as an integer combination of cosets. It is a union of full-rank cosets up to sets of density zero. Positive upper density of the marked set is impossible. This proves that almost surely every point in the invariant law lies in an almost-full rational coset.

For fixed upper bound on the covolume only finitely many such cosets are possible. Their union is separated because a near collision between two full lattices repeats at positive density by compact recurrence, and removing sets of zero density cannot prevent all these collisions. If two cosets meet then the sum of their lattices is separated and has bounded indices over each. Take a maximal family of mutually disjoint cosets and use finite-index counts. Approximate the original stationary process in intensity by these finite unions. Thus all its sufficiently large ordinary Fourier means are on finitely many rational grids, by the countable intersection argument of the alternating intervals proof. Finally apply the large-amplitude anchor argument to the **original** set, Cohen on the resulting grids and the elimination of lower ranks by the gap. This removes even exceptional points of zero density.
