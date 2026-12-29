# Can the new kissing inequalities move the unrestricted bound?

## Benchmarks checked December 29

[Cohn's table](https://cohn.mit.edu/kissing-numbers) lists 4320 and **7117** for dimension sixteen. This supersedes 7319 in the earlier notes. I downloaded the [Kravatskiy certificate and checker](https://github.com/alexlegeartis/KissingNumbers/tree/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds) and ran the unmodified calculation in a separate directory. The relevant input was `neighbors_16.json.xz`, with SHA-256 of the decompressed bytes `cf6482937555c27797745abcb29a49505400334684b470839c61530900a7df95`. The [log](kravatskiy.log) gives 955373 boxes. To replay from that version of the repository, run from its root

~~~sh
python3 -SB -m upper_bounds --jobs 8 16
~~~

This is a replay of another author's checker. I have read the [method](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/ADAPTIVE.md) and have not completed an independent audit of that software. The [coupled constraint](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/COUPLED.md) joins the repeated-index and distinct-index contributions in a single sign test. The [bisector tests](https://github.com/alexlegeartis/KissingNumbers/blob/de3e44d961d94798916849defe1ae330709b1f6d/upper_bounds/BISECTORS.md) add charges that see potential fourth points in a spherical code. Each charge is expressed on triples but uses actual configurations to justify its sign.

## Tests in order

1. **Reoptimize the density fit on hypothetical bounds.** The current [flat fit](../flat/README.md) has numerical dual mass near 7259 at contact, with about 53 nearby. Even a very short enlargement of the support could make a difference. Impose a hypothetical weighted count with weights $(1-(s-1)/h)_+$ and upper bound 7117 for various $h$. This uses the squared distance $s$ in minimum-distance-one units. Check the effect before investing in verification. Exact kissing alone cannot move a continuous program.
2. **Transfer a useful range.** Extending the same proof to a larger angular cutoff by perturbation is only useful if one controls the derivative. The hinges in the common-neighbor counts and the integer jumps in their allowances are the likely bottlenecks. Try to get an inequality with a loss linear in the actual distance excess, distributed among the neighbors. Use it at every center.
3. **Strengthen the angular inequality.** Look for a noticeable gain by conditioning on two directions, especially at negative angles where the upper bounds for common neighbors jump. Try uniform residuals from the equality condition of the bisector bound. Keep the recovered data of the numerical optimizer available. The [rank and determinant tests](../determinant/bands/README.md) are nonlinear ingredients that could matter on the small projected sets.
4. **Return to sharpness.** A better two-shell count by itself cannot overcome the obstruction for one fixed-radius test followed by an ordinary Fourier inequality. Look at what the new charges tell us about the distribution or the geometry of the sites, especially for contact populations between 4320 and 7117. Any sharp proposal needs a second step beyond a fixed-range Fourier test.
## Sampled sensitivity, 01:22 UTC

Assume a hypothetical upper bound $U$ on the weighted count at every site. Subtract the weight times a nonnegative multiplier from the site inequality and add the multiplier times $U/65535$ to the normalized objective. [The patch](test.patch) does this on the [existing fit](../flat/fit.npz) with 50 extra radial samples from 1 to $1+\min(h,.01)$. Reoptimize all its variables. The [log](panel.log) has $U,h$, unused intercept, power (always 1), objective, multiplier and elapsed seconds.

| $U$ | $h$ | Sampled density objective |
|---:|---:|---:|
| 7117 | .001 | .02242783 |
| 7117 | .003 | .02242473 |
| 7117 | .01 | .02241093 |
| 7117 | .03 | .02237229 |
| 7117 | .05 | .02235765 |
| 7117 | .08 | .02235322 |
| 7117 | .1 | .02235159 |
| 6500 | .1 | .02181901 |
| 5500 | .1 | .02055255 |
| 4320 | .1 | .01848837 |

Run with the dependencies of the flat fit

~~~sh
bash repeat.sh
for u in 6500 5500 4320; do
    ABS=2e-6 TOL=.1 REF=2 U=$u bash repeat.sh .1
done
~~~

These are floating point objectives with the usual discretization errors. The last three use looser tolerances after a failure of CVXOPT at 4320. None of the hypothetical positive-width estimates have been proved here. The exact kissing bound concerns only $s=1$. The baseline certified upper bound is .022428352 rounded up. At 7117 even $h=.1$ only gives a 0.34 percent change in the sample model. At 4320 with the same width the sample estimate remains 26 percent above the target. Deprioritize certifying a direct transfer. Look at simultaneous constraints on the geometry of the contributing sites, including their distribution conditional on a pair. This has a chance to improve the kissing bound in its own right.
