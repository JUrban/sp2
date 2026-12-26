# Explicit six-site stability

Use the notation of [the local pairing estimate](../lead/layers/pair.md). For two critical triangles with the indicated relative discrete data, put
$$
 t=\max_i\{ |d_i|,\ \|v_i\|_2\},
$$
where $d_i$ is planar displacement from the reference position after normalizing $AB$ and $v_i=u_i-u_A$ is the shift error relative to $A$. Take $t\le10^{-4}$. Then
$$
 [ABC]+[EFG]\ge1+10^{-3}t.
 \tag{S}
$$
This suffices for quantitative pairing. One can weaken “critical” to the requirement that the six squared sides lie in $[1,1.02]\times[1.24,1.28]^2$ for the respective triangles, base listed first. This requirement already follows from the reference data, small $t$ and separation.

For any pair $ij$ used here write $r_i$ for the reference position,
$$
 L_{ij}=2(r_j-r_i)\cdot(d_j-d_i),\qquad
 \Delta_{ij}=L_{ij}+|d_j-d_i|^2.
$$
All reference squared lengths used below are sharp separation constraints. Thus if $k$ binary coordinates differ, $k\in\{3,4,7\}$, the rounding estimate gives
$$
 (1-2/k)\|(v_j-v_i)_{\text{differing coordinates}}\|_1
 \le L_{ij}+8t^2.
$$
For $AB,FG$ the squared excess bounds the error difference in sup norm. Put $w=\max\Delta_{ij}$ over the six triangle edges and $H=w+8t^2$. We have $w\ge0$, $|L_{ij}|\le H$ on these six edges and $L_{ij}\ge-H$ on all pairs used.

Write $d_i=(x_i,y_i)$. Normalization gives $x_A=-a$, $x_B=a$, $y_A=y_B=0$ and $0\le a\le H/4$. The following comparisons bound the normalized displacements without taking a limit.

* $L_{AC},L_{BC}=a\pm x_C+2y_C$, so $|x_C|\le H$ and $|y_C|\le5H/8$.
* $L_{AE},L_{BE}=a\pm x_E$ are both at least $-H$, hence $|x_E|\le5H/4$ and both linear forms are at most $3H/2$.
* $L_{CF}=x_C-x_F$ and $L_{CG}=x_G-x_C$ sum to $L_{FG}/2\le H/2$, so both are at most $3H/2$. This gives $|x_F|,|x_G|\le5H/2$.
* $L_{EF},L_{EG}$ give $|y_i-y_E|\le19H/8$ for $i=F,G$. The inequalities $2y_F,2y_G,2(y_C-y_E)\ge-H$ from $AF,BG,EC$ imply $-23H/8\le y_E\le9H/8$ and $-H/2\le y_F,y_G\le7H/2$.

Thus $|d_i|\le5H$. The internal error of $B$ has Euclidean norm at most $\sqrt7 H$. On $AE,CF,CG$ the rounding inequalities give full $\ell^1$ differences at most $7H/2$. On $AC$ we get $\|(v_C)_J\|_1\le6H$. On $AF$ we get $\|(v_F)_{J^c}\|_1\le16H$ since $2y_F\le7H$. The same bound for $G$ uses $BG$ **with $B$ as reference**, so in estimating $v_G$ one must also allow for $v_B$. Alternatively one may bound $v_G$ directly from $v_F$ using $FG$. We obtain
$$
 \|v_C\|_1,\ \|v_F\|_1\le(6+7/2+16)H,\qquad
 \|v_G\|_2\le (6+7/2+16+\sqrt7)H.
$$
In particular $t\le30H=30(w+8t^2)$ and $w\ge t/60$.

On the displayed triangle box every partial derivative of area in the squared sides is between $.1$ and $.21$. Indeed the derivative in $x$ is $(y+c-x)/(16\,[K])$ for area $[K]$, and the extrema of the area itself occur at the monotone corners. The inequalities are checked in [robust.py](robust.py). The bases do not decrease, and at most four leg squares can decrease by at most $4t^2$ each. Integrating derivatives along the two segments from the two reference side triples gives
$$
 [ABC]+[EFG]-1\ge .1w-3.36t^2\ge t/1000.
$$
This proves (S). Each squared base excess is also at most $5t$ by the triangle inequality.
