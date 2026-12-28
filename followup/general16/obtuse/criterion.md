# Common neighbors, obtuse angles and an integer correction

This extends the [unrestricted criterion](../../solo16/universal/criterion.md) for a better density search. Keep the notation there and all the candidates of the weighted version. The change concerns the credit available on an opposite long edge. It is valid without a short distance restriction.

Temporarily scale the minimum distance to one, write $d\ge T\ge 8/5$ for the squared length of that edge and $D=d/2-1$. If center $i$ has squared distances $r_i,s_i$ to its endpoints, put $v_i=r_i+s_i-2$ and $w_i=(1-v_i^2/e^2)_+$ with $0<e\le1/100$. Keep only centers with $w_i>0$ and write $m$ for their number. A new scalar candidate $a(d)$ for the maximum is valid if $a(d)\sum_i w_i\le1$. All the terms use the same taper on a given edge, so their maximum is valid too.

## A bound from dimension

Add the following candidate
\[
           \min\{1/16,\ 8(D-e-e^2)\}.
\]
It suffices to consider $D>e+e^2$. Let $p_i$ be the displacement of center $i$ from the midpoint of the edge. Then $2|p_i|^2=1-D+v_i$ and its axial coordinate has magnitude at most $e/(2\sqrt d)$. For different $i,j$,
\[
   p_i\cdot p_j\le (v_i+v_j-2D)/4 < -e^2/2.
\]
Their projections perpendicular to the edge still have strictly negative product since $e^2/(4d)<e^2/2$. Consequently $m\le16$. Indeed a larger set in dimension 15 has an affine dependence, equating positive linear combinations on disjoint nonempty sets. The two sides would have strictly negative product. This proves the claim.

## A bound using the radial excesses

Extend the earlier integer candidates
\[
        \min\{1/n,\ 32(D-e)-31/(n+1)\}
\]
through $n=15$. The argument in the earlier criterion is independent of the particular choice of the positive integer $n$.

Also for $1\le n\le15$ with respective slopes
\[
           q=112,64,40,28,21,16,13,11,9,8,7,6,6,5,5
\]
add the candidates
\[
       \min\{1/n,\ R(n+1)\},\qquad
       R(k)=qD+\frac{1-q}k-\frac{kq^2 e^2}4 .
\]

Indeed, for $D\le e+e^2$ we have $qD\le.0101q<(q-1)/16$, so the second entry is negative. Otherwise $m\le16$. For $m\le n$ the cap suffices, so assume $16\ge m\ge n+1$. The sum of squared distances between the $m$ centers is
\[
 m\sum_i |p_i|^2-\left|\sum_i p_i\right|^2\ge\binom m2.
\]
It follows that the mean $u$ of the $v_i$ satisfies $u\ge D-1/m$. Put $h=\max(0,D-1/m)<e$. Then
\[
 \frac1{\sum_i w_i}\ \ge\ \frac{1}{m(1-h^2/e^2)}
 \ \ge\ \frac1m+\frac{h^2}{m e^2}
 \ \ge\ \frac1m+q(D-1/m)-\frac{mq^2e^2}4=R(m).
\]
The first inequality uses the mean square and the last uses a square. Since $4(q-1)\ge256q^2/10000$ for all the listed slopes, $R$ is nondecreasing on $[1,16]$. Thus $R(m)\ge R(n+1)$, as required.

The [interval check](../../solo16/universal/long.cc) and [fixed point check](../../solo16/universal/integer.cc) include these alternatives only for certificates with `shares` equal to `obtuse`. All other inequalities and the density formula are unchanged.
