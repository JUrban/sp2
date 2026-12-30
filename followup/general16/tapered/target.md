# What weighted degree improves the new density bound?

[Exact calculation](target.py) · [Output](target.log) · [Two certificates and normalizations](../response/README.md)

A sufficient upper bound on the **full** weighted mean of common
neighbors is now **513.686**. This criterion applies on sequences
of balls attaining a positive upper density $\Delta$ at least
Barnes–Wall's. Write $H$ and $T$ for any joint limit of the weighted
base and triangle counts in [the paper](../response/response.pdf).
In particular $H>0$. The necessary inequalities from the files
[b500](../response/data/b500.json) and [b517](../response/data/b517.json)
are
$$
 T\ge M H+s_M\Delta+t_M,\qquad
 s_M=\frac{5000\cdot8!\,J_M(0)}{256\eta_M},\qquad
 t_M=-\frac{5000P_M(0)+h_M}{\eta_M}.
$$
Both slopes are positive. Take their convex combination with weights
$(517-m)/17$ and $(m-500)/17$ where $m=513.686$. The coefficient of
$H$ becomes $m$. If $T\le mH$ then $\Delta$ is at most the negative
ratio of the combined intercept to the combined slope,
less than $0.022327634470314$. The linked rational calculation also
finds the limiting $m$ for these two inequalities alone.

The [mean through contact alone](../mean280/marked/README.md) is
strictly below $512.997$. It does not imply the needed bound.
The [new sampled multipliers](bases.md) illustrate why the range
of the weights matters. A mean bound of 280 remains the much
more ambitious goal and would bring the density to within 1.195%
of Barnes–Wall's.
