# Degree-eleven witness and refined clique charges

**Result.** With [a45's original finite-star identity](../../a45/README.md), [its degree-eleven witness](../../a45/joint11.json), and the [D6 estimates](INTEGER.md), the finite average crop-volume gain is at least **0.0036138**. Thus the average crop exceeds $12.911905944812513$, and the density is strictly below $0.400228502448638$. Combining with [a19's exterior theorem](../../a19/README.md) at the same squared crop radius gives the strict upper bound **0.400196484168442**. The [audit driver](audit.py) includes the [supplementary checks](lift.py). We keep units of millionths throughout the argument below.

## Comparisons

Use the [joint proof](../../a45/JOINT.md), increasing the Chebyshev degree from ten to eleven. The [independent polynomial test](joint.py) follows [the degree-ten algorithm](INTEGER.md), with the original charge $45$ on $[0.30,0.49)$ and tolerance $0.00018$. The exact matrices have positive characteristic-polynomial signs for $\det(xI+A)$. The gain on a set of $79$ directions exceeds $2562.08$ for the sum of $q$ and the triple allowance $\sigma$. Each three-clique still has at least $0.0232$ left. For $77,78$ directions use a45's separate tests with gains $1933,2038$ and the same leftover per three-clique.

[The marked test](counts.py) retains an additional $6000\mathcal E$ for the total near-radius excess, checked by subtracting $0.006(d-2)$ on the first radial interval before multiplying by one million. This does not change the marked constants since the marked radius itself is middle.

## Adjusting the polynomial charge

Use [the integer recurrences](INTEGER.md) at each size $n=77,78,79$. The graph edge criterion stays at $u\ge0.48$. We lower the start of the nonedge charges to $s=0.146$. Use the following three rows from a45's coefficient search, in units of $10^{-7}$, for normalized Gegenbauer polynomials in dimensions $6,5,4$.

~~~
5065543  21277864  41101258  49702400  36553490  17124320  0  0  0  3038072
7718170  23188716  26000600  13817455
10372184 25132524  21082246   6330308
~~~

For $j=0,1,2$ put $t_j(u)=(2(j+1)u-j)/(j+2)$ and $y_j=f_j\circ t_j$, where $f_j$ denotes the polynomial from row $j$. The sign and slope tests in [the clique proof](../../a45/CLIQUES.md) hold with the lower endpoints now $t_j(s)$. For the one-anchor derivative estimate, $0.48^2+t_1(s)>0$ still ensures a positive original cosine whenever the projected cosine exceeds its lower endpoint. With two anchors the relevant interval extends down to $t_2(s)=-0.281$. The negative derivative bound for an incident coordinate follows from
$$
 (0.38+0.281\cdot0.38/0.8)/0.647<1.
$$
The remaining two-anchor estimates use the same upper absolute bound $0.30$ for a projected cosine in the part of the interval being integrated. Thus the ordered recurrences are unchanged except for the new polynomial coefficients, new lower endpoints and size $n$.

In the notation of [the combined estimates](INTEGER.md) keep $a=0.16736/24$ and $b=0.0232/6$. For $s\le u<0.48$ replace $W_*(u)$ with
$$
 \widetilde W(u)=\sum_{j=0}^2 d_j[y_j(u)-y_j(s)].
$$
This dominates the nonedge cost since $y_j$ is increasing and $y_j(s)\le0$. Use zero below $s$ and keep the original edge charge $700(0.5-u)_+$ above or at $0.48$. The polynomial charge never exceeds $10$. The [pair tests](paircheck.py) called by [lift.py](lift.py) certify the new polynomial directly alongside $q$ and the uniform $0.009$ for near pairs on $[s,0.48]$. The original checks cover the rest and the transfers still apply, since the total near-pair charge at the applicable corner of an $NNM$ triangle is below $60$.

With these coefficients the radial and gap charges remain below $6000$ and $700$. The principal terms are now
$$
 a n[B(nc_0-h_0)-506 b_2 c_1]+b n[b_1(nc_0-h_0)-506 c_1]
 >462,\ 559,\ 658.44
$$
at $n=77,78,79$ respectively. Each includes the four-cap intersections and the three-clique residual. In using a subset of near directions, one may take only its clique intersections. At each point their third-order excess is at most that for all caps since the excess is nondecreasing in the multiplicity. The radial charge on a subset is at most the available charge on the whole star.

## Star cases

* At least three middle directions give more than $4178-270$. At most two and $n\le74$ give more than $1475+4\cdot1325-2400$.
* For two middle directions and $n\ge75$, mixing the marked prices and averaging the two marks as in the joint proof gives more than $(1399+4178)/2-90+1727$.
* With at most one middle direction and $n=75,76$, use the radial and angular tests for more than $1475+2\cdot1325-1200+1727$.
* For $n=77,78$ and at most one middle direction, the marked test with price $90$ if there is a mark, or the radial test at $78$ otherwise, gives more than $1399$ plus the needed radial charge. Add at least $1933+462$ for $77$, or $2038+559$ for $78$.
* For $n\ge79$ and at most one middle direction, select any $79$ near directions. The marked test if there is a mark, the radial test at $79$ if $n=79$ without marks, or the radial test at $80$ otherwise gives more than $365.56$ plus the needed radial charge. Thus the total exceeds
$$
 365.56+2562.08+658.44+3081(0.009)>3613.8.
$$

This proves the result by summing the star comparison. The script separately audits a45's choices $s=0.15$, $a=0.1672/24$, $b=0.023/6$, $v=0.1673$ with [its polynomial rows](../../a45/threshold.py). They give respective gains exceeding $455,552,651$. Even using $2557$ for the degree-eleven joint gain and $365$ for the radial comparison, the last sum then exceeds $3600$.

