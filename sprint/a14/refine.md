# Parameter refinement for the five-point argument

For $n\ge2.14\cdot10^{28}$ the [five-point proof](duplicate.md) with the following replacement constants gives
$$
 -\frac{\log_2\Delta_n}n\ge \tfrac12\log_2(2\pi/e)+2.3523\cdot10^{-11}.
$$
The [directed checks](refine.py) use the identical matrix construction. In the packet and shell proof, assume $q\ge .6366197$, hence use $.31830985$ instead of $.3183$ in the definition of $B(L)$. For $3.8901\le D\le4.237$ take the bounds
$$
 C>.90825,\qquad \beta>1.849949,\qquad \beta/h^2<1.834714.
$$
The new $C$ in the $J\ge.51$ tail exceeds $.9335$ and the same $.001$ rate applies. All other matrix and geometric inequalities are unchanged, using 290 certified subintervals. On the short shells take 26 intervals verifying the same margin $.00005$. On the long shells use 3430 intervals and margin $.000005$, so the second rate in (2) becomes $.000004$ since $\log(3432)/m+10^{-7}<.000001$ at $m\ge10^{24}$ and the tail beyond 4 has the same margin. The rate $.00005$ in the final bound after (6) becomes $.000002$, still more than enough for (1) at $m\ge10^{24}$.

Use $Y_0=3.95321$, $c=.318245$. The replay checks $x-1/(4x)>3.8901$, $p(1-b)>.6366197$ and $1/\pi-1.025Y_0^2 e^{-\pi Y_0}>c$, so the change of slit coefficient is valid by [the sharper bank inequality](optimal.md). The bounds $b<2\cdot10^{-10}$, $A>54000$, $|U|\le c/A<6\cdot10^{-6}$ still apply to the rest of the [effective contour proof](../a15/slit.md). It follows as in the final paragraph of the five-point proof since $m b^{5/2}\ge\log m$ at $m=1.07\cdot10^{28}$ and the gain is at least $(1-100\sqrt b)b/(2\log 2)$.
