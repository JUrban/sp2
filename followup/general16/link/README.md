# Can short relations explain the loss at 11.75?

This is a numerical diagnostic for the [projected partners proof](../cone/cone.pdf). The pair and triple masses do not have to come from a configuration. The sample omits permitted angles. The extra exclusions are hypotheses for testing the sensitivity of the optimization. Some of them can fail badly even for the intended equality cases.

Take an unpaired set of contacts with products on a finite sample from $[-X,-15/8]\cup\{-1,0,1,2\}$. In [test.py](test.py) the variables $w$ are the mean numbers of each inner product at a member. The variables $z$ count triples per member, invariant under relabeling the three points. Use angular moments for $w$ through degree 13. For each member, project the others to its orthogonal complement and use the matrices of zonal sums through degree seven indexed by product with the member. Average over the members. The degree zero matrix has an extra row and column containing the means. We let the size vary, keeping upper and lower bounds on the ratio between a pair count and the corresponding sum of triple counts.

Maximize the approximate expression on the left of the energy test of the paper minus its allowance, per unpaired contact. The offset uses the shell comparison for large $U$, replaces its term $625/U$ by $625/4320$, and uses $0.00808$ per missing contact after accounting for the moment terms. A positive residual indicates a difficulty for this relaxation. The values of $H$ here are trial thresholds.

For $v,x,y$ contacts with $v\cdot x=v\cdot y=2$ and $t=-x\cdot y\in[15/8,2)$ we have
\[
 |x+y-v|^2=4-2t\in(0,1/4].
\]
This small vector is orthogonal to every contact having integral products with all three, apart from the possibility of a parallel contact in the endpoint case. One might hope this rules out the triple in large configurations. In the following test mode 1 assumes this exclusion. Mode 5 additionally removes triples with all products in the continuous interval and strictly positive squared length for their sum. Mode 7 also removes the exact sum relations $x+y=v$.

Execute `python -B test.py` with the environment for the cone search. See [the log](test.log).

| $X$ | $H$ | No extra exclusion | Mode 1 | Mode 5 | Mode 7 |
|---|---|---|---|---|---|
|3.20|0|0.52462|0.52371|0.52371|0.52372|
|3.32|19|0.45971|0.45919|0.45915|0.45916|
|3.44|78|0.08718|0.08681|0.08680|0.08680|

There is little sign of an improvement from the new exclusions alone. In the first row the sample assigns about 300 partners to $t=15/8$ and about 14 near $t=2.93$. The latter partners have almost all mutual products two, close to a regular simplex after projection. A more promising test could exploit the simultaneous restrictions on products with this entire group or the compatibility of such groups at adjacent contacts.
