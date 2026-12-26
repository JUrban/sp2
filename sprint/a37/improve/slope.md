# A shallower detour condition

In [the packet theorem](README.md) the ratio condition may be weakened to
$$
 D\ge D_0+1.23(1-\sigma)_+.
$$
All constants, the range $.99\le\sigma\le1.01$, and $m\ge10^{12}$ remain unchanged.

Only $\sigma<1$ needs proof. As in that argument put $r=1-\sigma$ and $R_D=\sqrt{1+D^2}$. Both $\gamma$ and $\delta$ stay nonnegative since $1.23\cdot.99>D_0-1+.01$. Also $g\le g_0$. Instead of requiring $\kappa\ge\kappa_0$ it suffices to show $h\ge h_0$. Indeed,
$$
 4(h-h_0)=\sigma(D+R_D)-(D_0+R_{D_0})-\sigma^2+1
 \ \ge\ r\left[.99\cdot1.897\cdot1.23-(D_0+R_{D_0}-2)-r\right]\ge0,
$$
using $D_0/R_{D_0}>.897$, $R_{D_0}<2.266$ and $.99\cdot1.897\cdot1.23>2.309$.

To see sufficiency, for each fixed residual center the left side in (5) with the actual parameters decreases as $h$ increases at fixed $g$. Here $\kappa=h+g$ increases and the ratio $\kappa/h$ decreases, so the truncation radius increases. Bound it by replacing $h$ with $h_0$, hence $\kappa$ with $\kappa'=h_0+g\le\kappa_0$. Every inequality in (4) still holds at $(h_0,\kappa')$ since each left hand side is nondecreasing in its second parameter. This proves (5) with the same constants by the cap argument, including in the case $C=0$. No monotonicity of the center is needed because the bound holds uniformly.

All other arguments are unchanged. In particular with $|\partial_u\log\sigma|<.208$ the ratio cost becomes $1.23\cdot .208=.25584$.
