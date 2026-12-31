# Why separate signed-axis problems are insufficient

The [four-block trial](../links.md) would already need $n\le481$ around two inner points $p,p'$ at squared distance five, before any positive charge. On this grid choose
$$
p=(e_1,e_1,0,0),\qquad p'=(-\mathbf1/2,0,\mathbf1/2,0)
$$
in four-coordinate blocks. Here is an exact **fractional** assignment on the 10265 outer candidates not forbidden by these two. Its total is **482.0275806562**. It passes both of the following families.

1. For each of the 96 symbols $h$ (a block and a signed unit vector in any of its three colors), the marginals of the outer points $y$ with $y\cdot h=1$ come from a probability distribution on actual two-separated sets of such points.
2. For all 15840 vectors $h$ of unit length with $2h\in K$, the sum of the marginals of $y$ with $y\cdot h=1$ is at most sixteen less eight for each of $p,p'$ having product one with $h$. Here $K$ consists of vectors in $(D_4^*)^4$ whose four colors agree. The list comes from one block of squared norm four, two blocks of squared norm two or four unit blocks of the same color in $2h$.

The point probabilities in different views agree. Joint events are **not** required to agree. No actual configuration above 481 has been found here. Additional perspectives could use joint probabilities, or full distributions in the second family. The result only rules out this particular relaxation.

## Replay

Run the [checker](check.py) with the [fractional witness](witness.json) alongside using the Python standard library.

~~~sh
python3 -ISB check.py | diff -u check.log -
~~~

The witness has denominator $10^{10}$. The checker computes the orbits under independent even signed permutations in each block fixing the two roots pointwise. One weight per outer orbit is given, with omitted entries zero. For each symbol orbit the witness lists a collection of compatible sets at one representative and the mass on each set. Any unused mass is put on the empty set.

For a fixed symbol $h$ the part of any outer orbit incident to $h$ is transitive under its stabilizer. Indeed this fixes one of the three symbols of the outer point, and the other two are in independent blocks. So averaging the listed sets under this stabilizer gives equal probabilities within each part. The checker verifies that these probabilities dominate the requested marginals. Thinning each inclusion independently to the requested probability preserves compatibility. The three symbols have different colors, so membership at a fixed symbol identifies its role uniquely.

The last test uses all direction orbits under the same product group. The [signed-axis lemma](../../../sparsegrid/halves/axis/README.md) motivates these inequalities. In the marked case, if $p\cdot h=1$, all the residual vectors $y-h$ have product at most $-1/2$ with the unit vector $p-h$ and are mutually nonpositive of squared length two. Summing them gives at most eight choices. Two marks would have opposite residuals and no $y$ is possible. The negative result only uses that the inequalities are satisfied.
