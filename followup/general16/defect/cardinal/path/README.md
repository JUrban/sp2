# Can paths on conflicts absorb the negative entries?

Take two independently placed copies $X,Y$ of Barnes–Wall. [The signed function](../cardinal.pdf) gives a matrix of row and column sums one. Write $c(r)$ for its value at squared length $r$. The positive entries are exactly at distances below two, the conflicts. We want a nonnegative matrix with the same sums on just those entries.

For $p\in X$, $q\in Y$ and $d=q-p$ with $c(|d|^2)<0$, try $p'=p+s$ and $q'=q-t$ in the two lattices. Require $|d-s|, |d-t|, |d-s-t|<2$. Add the same amount at $(p,q)$ and $(p',q')$, subtract it at $(p',q)$ and $(p,q')$. Both sums are preserved. In particular a sufficient test is to allocate $-c(|d|^2)$ to such paths with total subtractions at each conflict bounded by its original positive weight. A path of length three is just one option. Longer paths are needed for very long edges.

## First test

Restrict to $4<|d|^2<6$ and to contact steps $s,t$ in the respective models. On each side form a probability vector with entries proportional to $w(|d-s|^2)$ for $|d-s|<2$, and likewise for $t$. Let $f$ be the maximum amount that can be coupled under these two marginal upper bounds and the remaining conflict test $|d-s-t|<2$. If $f\ge f_0>0$, normalization gives a path distribution using at most $1/f_0$ times each marginal.

For an edge at displacement $v$ with $r=|v|^2<4$, put
$$
 L(v)=\frac{w(r)}{c(r)}
  \sum_{\substack{s\in S\\4<|v+s|^2<6}}
  \frac{-c(|v+s|^2)}{\sum_{s'\in S} w(|v+s-s'|^2)} ,
$$
where $S$ is one set of 4320 contacts and $w$ is extended by zero at and beyond four. The denominator contains $w(r)$. Thus this endpoint costs at most $L(v)c(r)/f_0$. An upper bound $2L\le f_0$ would pay for both ends on this range, assuming that the couplings exist. Rotating the model rotates the argument of $L$.

[The script](trial.py) samples these two quantities separately with eight choices of $w$ and no rigorous rounding. Run with Python, SciPy, NumPy and mpmath. [Sample output](trial.log) first gives the largest loads on five axes for each radius. Then for each squared distance it gives the minima and second percentiles of the coupling fractions on 500 samples. These use two random directions and Householder maps into a common direction, not independent uniform rotations about the axis.

Using $w=c$ within squared distance four gave sampled loads up to 0.194 and a coupling fraction as low as 0.284. The third column $w=c/(1+30c)$ reduced the high load to 0.152 while the lowest sampled coupling fraction increased to 0.516. Neither sampled extremum is a rigorous bound.

**Exception.** In a deep direction $h\in X^*$ of squared norm three the largest projection of a contact on the unit direction is $2/\sqrt3$. This follows from integrality and $|h-s|^2\ge3$, with examples attaining the bound. Taking $d$ on this ray with $|d|^2\ge16/3$ gives no contact step with $|d-s|<2$. The next shell has additional options. Contacts by themselves cannot solve even the first test.
## Unrestricted steps still fail

[Proof](three.md) · [Rational check](cap.py) · [Output](cap.log). For a whole interval of negative entries a pair of orientations leaves **no** three-edge path, even if the steps on the two sides can be as long as needed. This is stronger than the failure of contact steps alone.
