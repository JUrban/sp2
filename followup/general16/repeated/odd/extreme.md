# The exact combinatorial maximum for large rank

Use the [rejection price](plan.md) once more. Even without separation it improves the occupancy bound. Put $a=3/2$. Suppose the total weight $W=\sum2^{-k_i}\ge a^r+r/2^r$ for some $r\ge5$. Allow the extra parity bit of case II. Except for the first assigned group, the bound per group is $1/(4x)$ as before. Use $1/(2x)$ for the first group. For every $x\le1$ either the representative's incidence function is nonconstant, or $F\le2x$ and we are done with the whole bound on rejected weight $D\le(r+2)/2$.

Let $x,y,z$ denote the smallest prices, then infinity if necessary. The target $F>(8/9)a^r$ follows as below.

* If $x\ge2$ then $D\le(r+2)/8$.
* If $x=1$ then $F\le a^{r-1}+1$ and $D\le (r+2)/4$. At $r=5$ subdivide according to $y=1$ or $y\ge2$, using $F\le a^3+2$ or $D\le1/2+5/8$.
* If $x=1/2$ and $y\ge1$ then $F\le a^{r-1}+1/2$ and $D\le1+r/4$. The $r=5$ case with $y=1$ needs the stronger $F\le a^3+1.5$. With $y\ge2$ use $D\le1+5/8$.
* If $x=y=1/2$ use $F\le a^{r-2}+1$. At $r=5$, $z=1/2$ gives $F\le a^2+1.5$, otherwise $D\le1+1/2+4/4$.

Thus $t=r$. Pick $r$ witnesses as coordinates. If one witness sees accepted neighbors spanning affine dimension at most $r-2$, fix its bit and bound their weight by $.5 a^{r-2}$, so $F\le a^{r-1}+.5a^{r-2}=(8/9)a^r$. Thus all witnesses have rank at least $r$. Any additional rejected label corresponds to an affine combination of witness bits. Unless its bit is constant one, it forces another independent difference on a set of words of product probability at least $1/3$ under independent bits of bias $1/3$. For a single repeated bit the two witnesses differ in the accepted span. For two or more bits, probability of one is at least $4/9$, while all contributing bits are simultaneously one with probability at most $1/9$. If the bit is constant one, at most one label fails to lose another dimension. Thus no extra label is possible. Attainment forces the full cube and no edges among the witnesses. Case II is then impossible since the radical parity of all occupied lifts agrees with a linear function of projection on the cube and on these $r$ extra elements, contrary to spanning. The earlier extremal construction therefore attains the exact bound in case I.
