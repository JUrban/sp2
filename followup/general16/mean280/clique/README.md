# Can nested contact counts reach the sharp value?

[Quantities on cliques](plan.md) · [Code](links.py) · [Command file](test.sh) · [Log](test.log)

This is a numerical test. No bound or obstruction is claimed. Must a set $S$ of points at radius two in dimension sixteen with squared distances four and values in $[6,16]$ have size at most 4320 **if** its mean touching degree is at most 280? This could help convert bounds on triangles into bounds on contacts. See the [density implications](../../response/README.md). Even the mean degree hypothesis would itself need proof for the main application.

One can reduce a counterexample to size 4321 by taking a subset of that size. The expected mean degree for fixed smaller size $m$ is the original mean times $(m-1)/(|S|-1)$. The immediate gap assumption is preserved. The last four fits use this reduction. The first two allow mixtures of stars, so the ratios are aggregate ratios. All orders count, with the original center treated as the first member of each clique.

## What is compared?

* Start with the [successive links](plan.md) and their three-point positive matrix conditions through clique size five. With mean degree at most 280 the fitted size is around 4339. The squared distance list is the six Barnes–Wall values together with $6.75,7.5,8.5,9.25,10.5,11,11.5,13,14,15.75$.
* Count [opposite diagonals](opposite.py) of quadrilaterals with four contact sides in each link for which two further levels are available. For squared radius $R$ the points touching both endpoints of a diagonal of squared length $a$ project to a sphere with squared radius $R-(R-2)^2/(R-a/4)$ in dimension $15-k$, provided the endpoints are independent and the result is positive. If the denominator vanishes there are no such points. If the result vanishes at most one is possible. The projected distances are unchanged. The counts among the projected points agree with those for the other diagonal when interchanged. A contact for the second diagonal gives $D_{k+2}(a)$. Apply two-point inequalities in each code and moment conditions on their sizes. The fitted size is still around 4339.
* Take size 4321 and just the eight squared distances $4,6,8,8.5,10.5,11,13,14$. Through clique size four with both diagonals and linear marginal equations from size, the fitted minimum mean degree is about **278.63**. Around 840 and 500 neighbors per point are at squared distances 8.5 and 10.5 respectively.
* Add [a second marked point](second.py) to the projection at one point of $S$. For marked $x,y$ take third points $z$ with (i) $|z-x|^2=4$, (ii) a contact at either $x$ or $y$, or (iii) $|z-x|^2\in\{4,6\}$. Form the positive moment matrices on the orthogonal complement of $x,y$, grouping by both distances to $x,y$. The fourth point gives a second choice for $z$ and the six distances are shared across all permutations. A point touching the other three gives $E_2$ and a four-cycle gives the corresponding opposite-diagonal count. In (i) the extra unmarked point marginalizes with multiplicity $4321-3$ on each ordered path of length two. All three tests still give fitted means below **278.7**. Including six has the largest effect.

These numbers cannot be read as a real construction. There are accuracy warnings, only finitely many harmonic conditions, and even exact feasibility would leave the realization question. The support restricts the tests, especially the last four. The entirely discrete set with no antipodes could be impossible for arithmetic reasons. A useful next test would compare these distributions across different original centers.

## Replay

Run the command file with Bash, Python, NumPy, SciPy and Clarabel. No input data are needed. The settings use one BLAS thread. The numerical size normalization uses $4320/4321$ rounded to double precision. Ignore solver-dependent last digits. Only order zero of [the size test](rank.py) is used. Higher orders there would impose additional design hypotheses.
