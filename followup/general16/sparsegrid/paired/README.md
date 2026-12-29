# A sharp bound with four-step periods on all 2048 parities

[Six-page proof](paired.pdf) · [LaTeX source](paired.tex) · [Plan](plan.md)

With squared separation eight, choose arbitrary classes from $H/4\mathbb Z^{16}$ for $H$ the integer lifts of the extended Hamming code. The exact maximum is **1,048,576 of 134,217,728 sites**. Dividing coordinates by $\sqrt2$ gives the proposed optimum $\pi^8/(16\cdot8!)$ for unit balls under these restrictions.

* [Page 1](paired.pdf#page=1) gives two inequalities. Equality in the density bound forces every squared distance to be even in unit ball coordinates and every translation by twice an affine word to be a period in integer coordinates.
* [Page 2](paired.pdf#page=2) gives the upper bound also when each center is within $(2-\sqrt3)/2$ of the scaled grid, with strict inequality in the tolerance and unchanged periods. In the exact grid deleting and adding at most $4096d$ sites recovers all 31 additional periods if the count is $d$ below the maximum.
* [Pages 3–5](paired.pdf#page=3) prove the bound using two types of centers according to a single translation. [Page 6](paired.pdf#page=6) proves that a scalar Fourier certificate in the stated class cannot be sharp.

The bound uses the period condition. With no period requirement see the [contact criterion](../flow/faces/README.md) allowing arbitrary occupation on 1152 parities and charging excess on all 2048 to certain contacts. We have no general bound of $1/16$ in number density on the full grid with arbitrary periods.

## Verification

The two integer tables [weights.txt](weights.txt) and [affine.txt](affine.txt) appear in full in the paper. Run with assertions enabled in this directory.

~~~sh
python3 -ISB check.py
g++ -std=c++20 -O3 -march=native -Wall -Wextra -pedantic direct.cc -o /tmp/four-step
/tmp/four-step
~~~

Compare [Python output](check.log) and [GCC output](direct.log). The [first test](check.py) uses the standard Python library and Walsh transforms. The [second](direct.cc) enumerates all the physical orbits and the scalar obstruction, and uses direct signed sums with different frequency representatives to check the matrix inequalities. No search packages or prior lattice results enter the two upper bounds.

## Discovery

The scalar calculation stopped at about 126.993 against a target of 128. Marking opposite ends of the all-twos translation brought the numerical target within reach and gave a price for singletons of about 0.000605 on a unit diagonal. The [related test for a different period group](../partners/README.md) had left a gap. Here we retained only the large entries. For the two matrix entries involving paired sites we imposed exact vanishing of the residual transform at the ten apparent zero modes, including the origin. These conditions have rank four on the retained support. The remaining small cone program can be made strictly feasible, including explicit penalties on odd pairs and Fourier energy outside the annihilator of the affine translations. Rounding free variables in the affine solution space to a binary grid and restoring the four equations gave the printed tables after clearing denominators.

Adding the half-integer translate of $H$ is a substantial change. The new group has order $2^{28}$ and has fewer symmetries from sign changes. A numerical test with 179 orbits gave a ratio around 1.0335 using just the all-twos partner. This is a diagnostic about the relaxation. We have no example above the proposed bound.
