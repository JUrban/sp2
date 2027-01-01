# Exactly 4320 possible simultaneous contacts on the reciprocal grid

[Five-page paper](contacts.pdf) · [LaTeX](contacts.tex) · [Coordinate and arithmetic checks](check.py) · [Output](check.log)

Let $L$ be Barnes–Wall of minimum length two, $G=L^*$. A center in any unit ball packing on $G$ has at most 4320 contacts. This is sharp with arbitrary occupancy and no periods. It uses no restrictions on the mutual products of the contacts beyond grid membership and separation. All 522720 possible positions participate in the count.

* An external contact excludes eight of the original 4320 positions. Each missing position can be used at most eight times, by a projection estimate. The full argument is on pages 1–2. No computation is needed.
* Every star with 4320 contacts has vector sum zero and matrix sum $1080 I$. The two errors are at most $16h/7$ and $16h/3$ respectively, in Euclidean and nuclear norms, with $h$ the number short of 4320.
* A star with 4319 contacts determines a unique candidate for completion. Take the negative sum of all the star vectors. It has length two and restores the correct second moments too. The determinant argument on pages 3–4 is what forces this. A squared separation three from one of the existing contacts is the only possible obstruction left by the proof. Page 5 describes a necessary pattern of eight inner products for this obstruction. The pair given there is not known to be part of such a star.
* These statements do not prove the density bound on the grid. For the ambient Euclidean problem the sharp kissing bound is itself open. See [the unrestricted kissing bound](../../angular/record/README.md).

Run the following with the Python 3.10+ standard library.

~~~sh
python3 -ISB check.py | diff -u check.log -
~~~

The script generates both short shells needed in the count and checks the eight incidences for every external contact candidate, the planar and higher rank numerical comparisons and the pair on page 5. The proof uses the elementary packing estimate obtained by summing a quadratic weight on a ball. No earlier packing theorem is needed.

[First question](plan.md) · [Earlier argument by labels and the rank idea](defect.md). The paper supersedes the exploratory argument.

**[Contact deficits and missing periods](torus/README.md)** gives a sharp averaged criterion on all 256 phases, with a price for missing periods. The local variant applies on approximate grids in varying orientations and permits some pairs at squared distance five.

[Exploratory mixed-shell and Fourier calculations](search/README.md) test whether this count can pay for neighbors at squared distance five.
[Common contacts](chord/README.md) gives two lower bounds for the overlap between contact stars at squared distance five, using both contact deficits and the number of further pairs at squared distance five. See also the [separate inequalities for two groups of contacts](../columns/plan.md).

[Counting common contacts through two caps](cone/README.md) bounds the contact deficit from below using shared counts at squared distance five. It implies sharp density for mean shared count at most 4.5, including the case without triangles of squared sides 4, 4, 5.
