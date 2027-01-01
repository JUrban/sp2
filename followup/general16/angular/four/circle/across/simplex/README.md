# The exceptional seven neighbors

[A new refit](plus.json) · [Verification at all degrees](verification.log) · [Exact comparison](seven.py) · [Comparison log](seven.log) · [Discovery](profile7.py) · [Search output](profile.log)

The [earlier four-point table](../README.md) at 5000 directions fails a further conditional inequality that survives small perturbations and needs no symmetry or arithmetic in its statement. Reoptimizing, 5000 formal directions still pass this test, the earlier all-degree constraints, the projected caps and the stated rank-16 Walsh test. These are formal laws of at most four marked directions. None of these tests asserts the existence of even one such set of 5000 points.

## Continuous inequality

In a set of unit vectors with distinct inner products at most $1/2$, put $[x,y]=8x\cdot y$. Fix three distinct vectors $x,y,w$ with
$$
 ([x,y],[x,w],[y,w])\ \text{within }10^{-5}\text{ of }(-1,2,4)
$$
coordinatewise. Use the same tolerance $\delta=10^{-5}$ throughout. Take all remaining vectors $z$ with both $[x,z],[y,z]$ within tolerance of 4. Give them weight one if $[w,z]$ is within tolerance of 1 or 4, weight $1/2$ if within tolerance of 2 and zero otherwise.

**The total weight is at most six.** Write $h$ for the number of these vectors, including those of weight zero, and $s$ for their sum. Then $|s|^2\le h(h+1)/2$. For $h\ge8$, Cauchy with $x+y$ gives
$$
 (8-2\delta)^2\le 4(14+2\delta)(1+1/h)\le (14+2\delta)36/8,
$$
which is false. For $h=7$, direct expansion gives $|s-4(x+y)|^2\le18\delta$. If any weight vanishes we are done. Otherwise round each $[w,z]$ to $1,2$ or $4$. Their integer sum differs from 24 by at most $8\sqrt{18\delta}+15\delta<1$, hence equals 24. The total deficit from seven fours is four. Each one costs three, each two costs two. Thus there are exactly two twos and the weight is six. At the exact angles the seven neighbors form a regular simplex after centering.

## Evaluation and refit

In the antipodal table $Q$, let the six signed coordinates be the products for $xy,xw,yw,xz,yz,wz$ on four distinct lines, in the same units as above. Write $q_j=Q(-1,2,4,4,4,j)$ and $p$ for the total at prefix $(-1,2,4)$. On $n$ lines, conditional averaging gives the necessary inequality
$$
  (n-3)(2q_1+q_2+2q_4)\le 6p .
$$
The factor two in the weights counts both choices of sign on the fourth line. At 2500 lines the original law, the law excluding two patterns and the two earlier Walsh refits all score above 6.16. The new one scores **5.99981452**. The previously checked rank-16 lower estimate for row coincidences is about 2.09264, below even the $0,4$ part of the upper estimate, about 2.09308. This computation tests one specific inequality. It does not construct binary labels. Thinning any of the five laws to 2160 lines passes the seven-neighbor test. Thus this cut alone cannot discriminate near 4320 directions.

For verification from here with the [existing environment](../../README.md), run

~~~sh
python3 -ISB seven.py | diff -u seven.log -
bash ../verify.sh 8 simplex/plus.json
~~~

The second command includes the all-degree verification for this table. It also checks the 799 patterns, projected cap conditions, shared counts and the specified finite marked tests. There is no need to run an optimizer. The extra command-line argument is interpreted relative to the parent directory.

The [optional numerical search](refine.py) augments the earlier refit with the displayed constraint. It was run at 2500 lines, with cutoffs 24 and 16 and Walsh parameter 16. The [fit log](refit.log) is exploratory. The discovery script enumerates possible projected simplex profiles and uses SciPy for separation. Run it with the two parent directories on the Python path and arguments `../fitted.json 2500`. Only the direct inequality and the checked data are used for conclusions.
## Five slots

The [five-slot extension](extension.json.xz) passes the [integer checks](extension.log) on 120,613 rows. Run `python3 -ISB ../../extend/audit.py plus.json extension.json.xz` here. Each matrix is positive definite, and its symmetrized four-slot marginal agrees exactly with the new table after summing with the specified weights. This is a positive five-slot distribution. Additional moment tests can use more information. See [the extension argument](../../extend/README.md).
