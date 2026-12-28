# Simultaneous volume allocation after two shells

[Thirteen-page paper](together.pdf) · [LaTeX](together.tex) · [Original plan and correction](plan.md) · [Insertion proof](../insert/insert.pdf) · [Smaller cell](../localcell.pdf)

**Theorem 4, page 8.** Take any packing of unit balls in dimension sixteen. Mark every site containing a rotated copy of both inner shells of Barnes–Wall. Each marked site receives the original lattice cell in its own orientation. These regions of volume sixteen have disjoint interiors, lie in the radius $\sqrt3$ balls and avoid the interiors of every other unit ball, including those at unmarked sites. The conclusion holds even when some actual Voronoi cells have volume less than sixteen.

The test needs neighbors only at distances two and $\sqrt6$. It is a one-sided inclusion, with no hypothesis about the absence of other sites or about the status of the neighbors. The [earlier assignment](../../../solo16/stars/stars.pdf) uses agreement through radius $\sqrt{12}$ and applies also to other periodic reference packings. The new theorem requires the Barnes–Wall shapes. Neither result bounds the proportion of sites that can fail the test. General optimality remains open.

## Why this takes more than a one-site bound

Two sites can be treated separately if their distance is at least $2\sqrt3$. For a closer pair the [insertion theorem](../insert/README.md) restricts every distance to the other site's two shells. The first seven pages treat sites sharing a contact. Ordering fifteen absolute coordinates and using lines in binary four-space reduces the problem to three sums. One exceptional displacement passes the distance tests. Its shared neighbors have an impossible determinant in the other lattice.

Without a common contact, ten quadratic identities handle the case without any contact to the other site's second shell. A contact to that shell gives a configuration of 36 lines. Its second moment is $24-4u^2$ in the notation of Section 8. The argument for smaller $u$ uses sixteen projections whose sum is known and whose values lie in one translate of the integers. This leaves squared distance ten. The 7560 remaining displacements all have sixteen shared neighbors giving determinant of absolute value eight in a putative lattice of covolume sixteen.

## Checks

From this directory, with Python 3.10 or later and assertions enabled, run

~~~sh
python -B determinant.py
python -B sums.py
python -B frame.py
python -B ten.py
python -B constants.py
~~~

These checks require the standard library only. Keep the parent folder and its [insert](../insert/README.md) subdirectory. Verify that prerequisite separately. The following links give the scope of each calculation.

* [determinant.py](determinant.py) checks the [sixteen rows](points.json) in Section 4. [Output](determinant.log).
* [sums.py](sums.py) verifies the factors of every group image and all coefficients of the ten identities in [sums.jsonl](sums.jsonl). [Output](sums.log). Regeneration with [findsums.py](findsums.py) is optional and uses NumPy, SciPy and SymPy. Run in a separate working directory.
* [frame.py](frame.py) checks the projected frame and all 1260 negative pairs, including the test on 8008 six-subsets for each. [Output](frame.log).
* [ten.py](ten.py) checks the shell enumeration, orbit generators, coverage and [ten determinants](ten.json). [Output](ten.log). All determinants in these checks are exact.
* [constants.py](constants.py) verifies scalar endpoint comparisons in Sections 3, 5 and 8. [Output](constants.log).

An additional check in [every.cc](every.cc) independently uses the other coordinate system. It tries all 7560 displacements without symmetry reduction, finds all 410 shared sites for each, and must produce a determinant of absolute value eight in **every** instance. The choice of minors uses a seeded random generator. This affects the number of trials only. A missing witness fails the run. [Output](every.log).

~~~sh
tmp=$(mktemp -d)
g++ -std=c++17 -O3 -march=native -fopenmp every.cc -o "$tmp/every"
OMP_NUM_THREADS=8 "$tmp/every"
~~~

The main logical checks for a human reader are the coordinate ordering and seven-pair split, the exact hypotheses for identifying a shared neighbor, the two ranges for the projected moment in Section 8, and the index-three passage from the projected contacts to the dual lattice. The proof draft is offered for review.
