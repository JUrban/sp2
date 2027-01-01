# Opposite diagonals and an average price

January 1, 2027, 08:29 UTC. Can we prove the [six-clique conclusion](../degree/README.md) with one more member allowed? The two bottlenecks are the excess at a full six-member cap and how many times a positive chord is charged. The second can be tied to the first through triangle counts on the sphere of contacts.

Fix a chord of squared length $8-2t$, $0<t<1$. Its $m$ common contacts project into a 15-dimensional sphere of squared radius $r=2+t/2$ at the midpoint. The chord between any two of them has squared length at most $4r<10$, so its product is $t/2$ if they touch, and in $[t/2-2,t/2-1]$ otherwise. On this projected sphere take
$$
 W(x)=(x+1-t/2)(x+2-t/2),\qquad 2b=r^2/15+(1-t/2)(2-t/2).
$$
It is positive definite with constant term $2b$, diagonal 12 and value 2 at contact. Thus $b m^2\le6m+2e$ where $e$ counts touching unordered pairs among the common neighbors. For every scalar $\ell$ we have
$$
1\ge 2\ell m-\ell^2(6m+2e)/b.
$$
This prices the chord. In each contact sphere in which it occurs, charge $2\ell-\ell^2(6+\tau)/b$ times $|G|$, where $\tau$ counts the other directions touching both endpoints. These three directions form a triangle with products $t,2,2$. The total charge is at most $|G|$ since $\sum\tau=2e$. The multiplier $\ell$ may depend on $t$ but must agree at all occurrences. This is the quadratic test on [opposite diagonals](../../../mean280/clique/README.md) used as a term in the modular inequality. We can combine it with the simpler cubic on the common contact sphere.

Normalize pair and triangle counts on each contact sphere per direction, then average the spheres with weights equal to their sizes. Write $E_t$ for the resulting number of other directions of product $t$ and $U_t$ for the sum of $\tau$ over them. Optimizing $\ell$ gives the price $|G|bE_t^2/(6E_t+U_t)$. This is an averaged statement, with a linear version on taking any common tangent in each $t$. A sufficient estimate is
$$
1+\sum E_t-4320\le4320\sum_{0<t<1}|G|b E_t^2/(6E_t+U_t).
$$
Indeed $n(n-4320)\ge4320(n-4320)$ at every size $n$. Summing first over whole spheres omits boundary terms of lower order in the volume. The value 4320 on the right, and counting ordered pairs in both sums, are essential.

Test only cuts which vanish on the Barnes–Wall contact sphere. The perturbation problem subtracts the table at this sphere, permits either sign on entries positive there, and keeps only the moment blocks on their null spaces. Fix the decrease of the opposite count at one. Then only a loss for genuinely unpaired directions matters. Include a linear bound on the weighted sum of long chords and also apply this bound conditional on every product. The search uses the apparent optimal price for caps through size six, assuming the equal-product endpoint maximizes the cap sum. This needs proof or a correction. Unpaired count at most 5000 is an exploratory auxiliary constraint. The finite programs and solver reports are numerical tests only.
## January 1, 08:40 UTC. A dual search

Use the projected degree zero covariance centered at the layer counts $(1,280,1024,1710,1024,280)$ on $(-4,-2,-1,0,1,2)$. Higher degrees through five are multiplied by powers of the projection radius to make the entries polynomial. At degree four require the five values on $-2,\ldots,2$ to annihilate $(1,-4,6,-4,1)$. At degree five require them to annihilate this vector times the argument. Each basis function on the contact class $2$ can be specified by interpolation from the preceding four. The alternating fourth-difference condition at order four is the one nonzero direction in the projected Barnes–Wall matrix. At order five the new condition is not forced by Barnes–Wall. It removes an invisible variation of the triangle table proportional to the tensor cube of the same fourth difference. Without it, maximizing a strict margin at the three missing integer triangles drives the margin to zero. The dual simply requires equality on all the integer triangles. With these restrictions there is one linear dependence. Even if this analysis of the search is wrong, all signs and all matrices can be checked directly on a proposed certificate.

The new basis only uses Chebyshev polynomials on three intervals $[-4,-3],[-2,-1],[0,1]$ and a separate value at two. A second long-chord inequality assigns weight one to each, or six below $-3.8$, and bounds the sum at each row by six. For the quadratic price use $\beta(t)=0.026t^2(1-t)$ for the coefficient of $\tau$ and put $a(t)=2\sqrt{4320 |G|b\beta(t)}-6\beta(t)$, with $|G|$ replaced by a lower bound. This corresponds to choosing $\ell$ so the triangle coefficient is a simple polynomial. Earlier price tests without the count of common contacts nested one level deeper failed. With six long neighbors allowed there is now a positive numerical margin that survives grid refinement. At seven the same relaxation fails by a wide margin.

From this directory use one BLAS thread, CVXOPT, NumPy and SciPy. A trial command with no warm start is

~~~sh
IT=50 LOOPS=7 PULSE=2,.026 SAVE=/tmp/trial python -u refine.py 5,3,3,0 5 5
~~~

For strict feasibility on the resulting grid use

~~~sh
TARGET=.25 SHIFT=1e-8 PULSE=2,.026 GRIDN=43 LOOPS=5 START=/tmp/trial.5.npz SAVE=/tmp/next python -u refine.py 5,3,3,0 5 5
~~~

[model.py](model.py) generates the inequalities, [solve.py](solve.py) solves, [scan.py](scan.py) evaluates, [refine.py](refine.py) selects additional rows and [see.py](see.py) displays numerical violations by the implied moment table. Some searches end with singular systems or inaccurate iterates. No numerical status is being used as a proof.
## January 1, 08:45 UTC. First exact certificate

The dual uses a positive price function on $[-4,-3],[-2,-1],[0,1],\{2\}$ against the slack $6-\sum q$ at a row, with $q=1$ on long chords, increased to six at products below $-3.8$. The two cap weights are $F_0$ and $F_{419/5000}$ normalized at $-4$. In the second one a size-six clique must be treated carefully. With $r=3.05505$ the offset $u$ of the sum of absolute products from $6r$ lies in $[6(3-r),0.000003]$. The sum of squares around this center is at most $8-6r^2/7+(u^2-2ru)/7$. A second-order Taylor majorant with coefficient 915 gives a convex quadratic in $u$ and just over $0.06$ to spare. See [bounds.py](bounds.py).

The first exactly rounded law failed the interval test near $(-4,-1,1)$, despite passing many refined grids. At $(-4,-1,1-\epsilon)$ its slope in the inward direction was positive. Requiring signs at extra points, including a few outside the Gram domain, repaired it. Two new inputs passed. [The stored one](sixcap.json) has basis degrees 6,3,3, margin goal 0.9 and extends the sample at the moving boundary by 0.006. The arguments of the six search steps in the preceding section were, in fact, as follows for this input. Use 6,3,3,0 in place of 5,3,3,0 with initial size 5 and projection degree 5, then GRIDN=53 LOOPS=6 SHIFT=1e-8 TARGET=.9 with the .4 file. Finally set EXTEND=.006 START to the .5 strict file and run [face.py](face.py) also with these options, then [snap.py](snap.py) on the face file and an output path. The trials depend on software versions. In particular older runs included an npz file read that is no longer needed. [The integer verifier](boxes.py) uses no search input besides the rational data.

This advances the sharp test from no six-clique to no seven-clique. In a cap of size seven all members touch each other by projection, so this is exactly the condition of at most six long neighbors. The earlier theorem's arithmetic branch still covers cases with larger caps. The unrestricted problem is unchanged. Before proceeding, check the sign proof with a second implementation and document the double counting, especially the factors two and three on triangles.
