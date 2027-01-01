# Eleven phases from signed hyperplanes

[Proof](eleven.pdf) · [LaTeX](eleven.tex) · [Replay](replay.sh) · [Previous contact rule](../finish/README.md)

A phase means one of the 256 translates of Barnes–Wall in its reciprocal lattice, for unit balls in sixteen dimensions. Occupation of the allowed sites is arbitrary subject to separation at least two.

* **Eleven arbitrary phases** give the sharp density bound $\pi^8/(16\cdot8!)$. A finite packing on ten phases injects into any given phase using displacements of length at most $\sqrt3$. All 16 phases of any binary affine four-space are allowed too.
* In fixed coordinates one may use any of **32,768 sets of 136 phases**. Choose one bit per nonzero binary normal on the sixteen coordinates. Theorem 3 gives the exact success criterion for the contact midpoint count. A set of signed half words on pairwise intersecting affine hyperplanes, with odd negative parity and pairwise nonpositive products, has at most sixteen elements.
* At twelve labels all exceptions to this placement test have affine rank five. There are [35 representatives](blocks/classes12.log) up to the full binary affine orthogonal group. Seven are covered by the [two-copy Fourier theorem](../../../../../integer/sections/twolayer/lift/deeper/README.md). At thirteen labels failure requires rank five or six. The exceptions concern a counting method. None provides a denser packing.

The full reciprocal grid and unrestricted packing problems remain open. Periodicity is not assumed. The argument does not use a lattice packing optimality theorem.

## How to verify

Use GCC with C++20 and OpenMP, Bash, xz, and Python 3.10+ without additional packages. Start in this directory.

~~~sh
THREADS=12 bash replay.sh
THREADS=12 LONG=1 bash replay.sh
~~~

The first command includes all checks through twelve. The second includes these and the longer thirteen-label check. The default is four threads. For extra bounds and undefined-behavior checks use CHECK=1.

### Signed words

[Pages 4–6](eleven.pdf#page=4) reduce seventeen words to small graphs. The direct computation [audit.cpp](audit.cpp) normalizes an ordered pair, using positive and negative masks and a full greedy coloring. [Output](audit.log) has one line-case row and 535 rows for the neighbor lists. The fields give the case index, the two additional neighbors or minus one for missing ones, vertex count and node count. The other computation [outer.cpp](outer.cpp) uses permutation orbits, additional leaf exchanges and a different branching rule. [Output](outer.log) includes the marked neighbor before the two additional neighbors. Both computations use the line lemma, which has a [hand proof](lines.md) in addition to the direct graph check. The discovery files for three-point tests, random search and hyperplane orbits are optional.

### Placements

[Pages 7–11](eleven.pdf#page=7) give the binary criterion and search. In [blocks](blocks) the main check uses [basis.py](blocks/basis.py), [orbits.cpp](blocks/orbits.cpp) and [block.cpp](blocks/block.cpp). The first seven lines of [counts.log](blocks/counts.log) have size, labeled candidates and retained representatives. The remaining lines for eleven and twelve labels give oriented bases, one- and two-label extensions, prefixes admitting a last choice, full extensions tested, placements tried at those prefixes and exceptions. The [longer log](blocks/thirteen.log) gives the analogous data at thirteen.

For [twelve](blocks/left12.xz) and [thirteen](blocks/left13.xz) we keep every exception including repetitions up to symmetry. The first two integers in each row are the base index and bit-exchange flag. The rest are the labels. Compare sorted output and then run [analyze_cases.py](blocks/analyze_cases.py) for the ranks and representative list. [shortcheck.py](blocks/shortcheck.py) tests the 35 representatives again by solving the linear equations on each four-space in each family, and checks their inequivalence. The independent computation [audit11.cpp](blocks/audit11.cpp) uses seven labels in the base and the opposite ordering rule. It has no input files and checks [over twenty billion extensions](blocks/audit11.log).

The thirteen-label run can also be split into disjoint zero-based, half-open ranges of base indices by supplying two extra arguments to block. For a complete run cover [0,17414) and add the seven integer columns of the reports on standard error. Exit code 2 is expected for a range with exceptions. The [initial search](blocks/greedy.py) and [plan](blocks/plan.md) are historical.
