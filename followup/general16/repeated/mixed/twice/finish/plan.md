# Can unit steps settle the mixed case?

After [the integral subset](../integer/integral.pdf), any qualifying point $t$ outside the eighth grid forces $w>14.4$ on $K$ with roots $D_n^{16/n}$ for $n=8,4,2$. Pair orthogonal roots in the last case. The fraction of $K$ occupied exceeds $0.9/n$. For any block take unit coordinate vectors $e_i$. The half-integral versus integral coordinate class is balanced, since otherwise $e_i\in K^*$ and $2e_i$ gives a class in $H$ of norm four, incompatible with detection on exactly 256 roots of $L$.

Use the two classes $s=0,1$. Let $p_s$ be their occupancies times $n$, hence $p_0+p_1>1.8$. Test a site against the $2n$ neighboring positions shifted by $\pm e_i$. Each position receives at most two steps, and two must be opposite. Thus $p_s\le1$ and the number of unpaired steps per position divided by two is at most $1-p_s$.

* On the proportion $r$ of coordinates where $2t_i$ is nonintegral, the two phase increments along $2e_i$ have distances summing to $1/2$. Either one has run length at most two or both have length at most three. Combined cost at least $r\min(p_s)/2$.
* On every remaining coordinate exactly one class has a half-turn step. This costs that class's entire mass off the endpoints. Sites at the endpoints send steps in all those coordinates to neighboring positions where the squared distance to $t$ is integral. On each class of neighboring positions those have fraction at most $1/k$, with $k$ the order of $2t$ on the index-two kernel. Extra cost at least $(1-r)\min(p_s)-1/k$.
* Thus $2-p_0-p_1\ge(\min(p_s)-1/k)/2$. For $k\ge3$ impossible. At $k=2$ we have eighth coordinates, so the sum of the run costs is at least $2/3$, giving equality as the threshold. At $k=1$ the inclusion $2L\subseteq K$ and $2e_i\in K$ imply $4t\in L$, hence $8t\in L_0$.

Check independently all details, especially common parity and the index-two character. If valid this forces every qualifying real point onto the eighth grid, settling the mixed denominators by the preceding corollary.
