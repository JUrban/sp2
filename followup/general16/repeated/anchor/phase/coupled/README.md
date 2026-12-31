# A stronger one-point test on the product

[Earlier test](../README.md) · [Combined count for three selections](../../../fourth/third/endpoint.md)

**Claim.** Take sites of an even unimodular lattice $L$ in dimension sixteen, separated by at least two. Let $t$ be a point with $8t\in L$ and $2t\notin L$. Suppose all values of $\sin(\pi|x-t|^2/2)$ at the sites have the same weak sign. The upper fraction of $L$ occupied is **below $39/800$**, equivalently the upper mass in units of 256 times number density is **below $312/25=12.48$**.

This improves the previous 12.8 in the unimodular case. The stronger statement uses the actual squared distances. An arbitrary additive constant can change the order-four comparisons.

## Proof

Use [the earlier proof](../onepoint.pdf) for $D_{16}^+$, giving a fraction below $1/21$. On $E_8\oplus E_8$ the order modulo the lattice is four or eight. Normalize each component independently by a lattice translation and a product of lattice reflections as there. Take a component of maximum order $k$, put $b=kt_i$ on that component, and use the states and the root inequality of the earlier proof, namely the inequality with self coefficient 16 and the weighted sum over roots. The two length-$(k+1)$ phase lists are $0\le(p+s)\bmod 2k\le k$ with $s=0,1$. Translate the sites within the factor by twice a lattice vector to normalize any even shift. As in that proof we can average over balls by first fixing the second coordinate modulo $2kE_8$ and counting on the first factor.

Write $B_s$ for the resulting upper fraction multiplied by 16, from the weighted inequalities selected here. The exact checks give the following bounds.

* At order eight both $B_s<39/50$ for every vector.
* At order four $B_1<39/50$ always. Both bounds are below $39/50$ if $|b|^2$ is divisible by eight. Their mean is below $39/50$ except possibly at $b=(0,0,0,0,1,1,1,3)$.

For order four write $b_i=4t_i$ on both components. The sign restricts
$$
   p_1+p_2+(|b_1|^2+|b_2|^2)/8\bmod8
$$
to the closed semicircle $[0,4]$ or $[4,8]$. If the last term is nonintegral there are just four consecutive phase levels on the first factor at any fixed second coordinate. Enlarge to five levels starting at an odd residue and use $B_1$. If it is integral and $b_2\in2E_8$ then $|b_1|^2$ is divisible by eight, so again we are done. Otherwise each component has order four. The parity of the second phase is balanced among the ambient second coordinates. Thus we can take the mean of the two bounds on the first factor. Interchanging components leaves just the case of two copies of the exceptional vector.

In that case the constant is three. A shift by twice a lattice vector in one factor interchanges the semicircles. Use the first semicircle. The $1024^2$ equally likely pairs of states reduce by the same reflections on each side and by interchanging sides. Use a weighted root inequality on the second component for each prescribed first state. The target coefficient of a reduced variable is the total number of ordered pairs in that orbit. The 209 weighted rows in [the joint certificate](joint.json.xz) cover every permitted variable with at least this coefficient after dividing the row multipliers by $10^9$. With $B$ the sum of those multipliers after division, the fraction multiplied by 16 is at most
$$
         \frac{256 B}{1024^2}
         =\frac{786818214409}{1024000000000}<\frac{39}{50}.
$$
Here no translation symmetry of the actual packing is needed. The joint inequalities and objective are averaged on limiting frequencies under the two finite reflection groups and the interchange, just as on a single factor.

## Checks

From this directory, with Python 3.10 or later and assertions enabled, run

~~~sh
set -eo pipefail
python -ISB check.py | diff -u check.log -
(cd .. && python -B -c 'import audit; audit.check8(True)') | diff -u audit.log -
~~~

The main verification uses only the standard library. The second uses NumPy, lifts states explicitly, and checks credits on ordered pairs by symmetrizing the inequalities. Both use exact integer comparisons. Run the [checkerboard verification](../verify16.py) as well for the other lattice.

For numerical discovery with NumPy and SciPy, the following commands generate both files in a temporary directory. The supplementary single tests replace 72 entries of the earlier table. Floating point LP solutions need not be unique.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
d=$(mktemp -d)
python search.py update "$d/extra.json.xz"
python search.py joint "$d/joint.json.xz"
~~~
