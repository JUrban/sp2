# A convex lower bound for four varying squared radii

Use the seven-dimensional [flag coordinates](../../flags/README.md) with squared crop radius $R=81/50$. This note explains [four.py](four.py). Write $s,b,c,q$ for the last four squared radii. For comparison use the regular minima $a_i=2i/(i+1)$ for $0\le i\le 3$. Set $T_4=r$, $T_5=rt$, $T_6=ru$, $T_7=rv$ with $0\le v\le u\le t\le1$ and
$$
 W=s+(b-s)t^2+(c-b)u^2+(q-c)v^2 .
$$
Changing variables as in §3 of the flag argument gives the exterior fraction by integrating a kernel $K(W)$ over this ordered tetrahedron. For $W\le R$ use zero. For $x=W-R>0$, set $p_i=x/(W-a_{i-1})$, $T_{i-1}^2-T_i^2=p_i z_i$ for $1\le i\le4$, and $Z_i=\sum_{j\le i}p_j z_j$. Then
$$
 K(W)=315\prod_{i=1}^4p_i\int_{z\ge0,\ \sum z_i\le1}
 (1-Z_4)\prod_{i=1}^3(1-Z_i)^{-1/2}\,dz .
$$
Indeed $7!/2^4=315$ and the Jacobian $r^3$ from the three final coordinates leaves $r^2=1-Z_4$ after changing $r$ to $r^2$.

## Computing rational samples

Expand only the three inverse roots, retaining terms through degree 13 before multiplying by $1-Z_4$. This is a lower bound since the discarded terms are nonnegative on the domain. Use the exponential moment recurrence of [the three-radius kernel](../../flags/direct7.md). With $d$ a common denominator of all four $p_i$, the array after the first three variables stores
$$
 A_{k,j}=\mathbb E[(4d)^k P_k (d Z_3)^j],\qquad k\le13,\quad k+j\le14,
$$
where $P_k$ is the degree-$k$ term of the product of inverse roots and the $z_i$ here are independent exponential variables of mean one. The fourth variable replaces $A_{k,1}$ by $A_{k,1}+d p_4 A_{k,0}$. Division by $(4+k)!$ for degree $k$ converts exponential moments to the simplex integral. Thus the truncated integral before the factor $315\prod p_i$ is
$$
 \sum_{k=0}^{13}
 \frac{((5+k)d-d p_4)A_{k,0}-A_{k,1}}{(4d)^k d(5+k)!}.
$$

## Interpolation and convexity

With the dot derivative and $e_i$ from §3 of the flag argument, the logarithmic derivative of the positive integrand including $\prod p_i$ is
$$
 S=\sum_{i=1}^4(1-p_i)+\tfrac12\sum_{i=1}^3e_i-e_4.
$$
Since $0\le e_i\le p_i$ and $|\dot e_i|\le1/4$, one has $0\le S\le4$ and $\dot S\le5/8$ for $W\le2.01$, using the checked inequality $\sum_{i=1}^4(1-p_i)>1$. Consequently $0\le K'\le4K/x$ and $K''\le13K/x^2$. No lower bound on $K''$ is needed.

Set $U=2000$ and use a grid of spacing $1/U$ up to $2.01$. For a positive integer $g$, on the interval starting at $R+g/U$ the maximum of $K$ is at most $(1+1/g)^4$ times its value at any point in that interval. The second derivative remainder bounds the excess of the linear interpolant of exact samples over $K$ by $13(1+1/g)^4 K/(8g^2)$ pointwise. At each grid point $R+(g+1)/U$ divide the truncated sample by $1+13(1+1/g)^4/(8g^2)$ and round down to a multiple of $10^{-14}$. This accounts for both adjacent intervals because the factor decreases with $g$. Use zero through $R+1/U$.

The code then optionally lowers sample values to make the interpolant convex. It checks the resulting values are nonnegative, nondecreasing and have nondecreasing successive differences. This gives a convex increasing lower bound on the kernel. Its integral is jointly convex and coordinatewise increasing in $s,b,c,q$ by the affine form of $W$. Therefore one may substitute lower bounds for the mean radii at a vertex by Jensen.

## Integrating the three remaining coordinates

Subdivide each coordinate into $D$ equal intervals, and restrict to the ordered tetrahedron. For each nonempty positive-volume piece, use Jensen again, evaluating at the mean of $W$. If a block of $n$ coordinates falls in interval $[i/D,(i+1)/D]$, its $j$-th smallest coordinate has mean square
$$
 D^{-2}\left(i^2+2ij/(n+1)+j(j+1)/((n+1)(n+2))\right)
$$
by the beta integral for uniform order statistics. Every piece has volume $D^{-3}/\prod n!$ over its blocks. The code stores the coordinate second moments, with denominator $60D^2$, and volumes with denominator $6D^3$. All checks and evaluations use rational arithmetic.
