# Short vectors and a common direction of stretch

**[Counting short lines](../sumfree/counting/README.md)**. The sharp bound holds above quarter occupancy when the short labels span at most nine dimensions in the full parity quotient. In this range the case with an odd relation has volume per site above 16.08. The new paper also gives geometric bounds without prescribed periods.

[One short pair, six pages](singleline.pdf) · [Length fifteen, five pages](fifteen.pdf) · [Earlier criteria](../folded/README.md) · [Rank five](../rank5/README.md)

A binary packing consists of whole cosets of $2M$ in a full lattice $M$ in dimension sixteen. This includes every full-dimensional packing preserved by reflection about each of its sites. The fraction $\alpha$ of the lattice sites that are occupied depends on the choice of $M$. The separation is two.

**Sharp bound.** At any binary rank, if $\alpha>793/2048$, the volume per site is at least 16 and equality requires only even squared distances. This uses the [companion lattice theorem](../../../solo16/single/README.md) when there is no odd relation on the short labels of $M/2M$. It improves $26333/65536$ in the [earlier criterion](../folded/README.md). The same conclusion holds for $\alpha>1/4$ if there are at most eight short lines.

**Independent of lattice optimality.** With $\alpha>1/4$ let $m$ be the shortest odd relation length, if there is one. Lines are pairs of opposite nonzero vectors. A short line has length below two.

| Hypothesis | Strict lower bound on volume per site | Proof |
|---|---:|---|
| $m=17$ | 16.079 | [One short pair, Section 4](singleline.pdf) |
| $m=15$ | 16.004 | [A common stretch, Section 5](fifteen.pdf) |
| $m\le15$ with at most $2m-2$ short lines | 16.034 | [One short pair, Section 4](singleline.pdf) |

A relation on four distinct short labels forces a signed sum of the four actual vectors to vanish. Consequently all pairs with the same label sum have a common output among their sums and differences. This observation in [Section 2](fifteen.pdf) works at **every** binary rank above quarter occupancy. It has no lower bound on the shortest odd length.

**Other applications.** The two certificates give covolume above 12.67543 for a lattice whose only short line has squared length at least two and above 12.92165 when it has squared length at least $32/15$. In the [remaining six-site case](../rank5/README.md) any packing at least as dense as Barnes–Wall requires 27 or more short lines on the fifteen four-set labels. Four-sets occurring exactly once have disjoint complementary edges. This restriction at $\alpha=6/32$ follows directly from the first certificate.

## Exact verification

Run with Python, NumPy and python-flint, assertions enabled, from this directory. The programs read [half.json](half.json) and [single.json](single.json) and reuse [core.py](../core.py), [verify.py](../verify.py) and the import [count.py](../count.py).

~~~sh
python -B check.py half.json
python -B check.py single.json
python -B multiple.py
~~~

Append `--fine` to each command for additional subdivisions. [Regular run](regular.log) · [Finer run](fine.log) · [Half](half.log) · [Half, finer](half-fine.log) · [Additional directions](multiple.log) · [Additional directions, finer](multiple-fine.log). The extra check uses the first witness. The source papers are [singleline.tex](singleline.tex) and [fifteen.tex](fifteen.tex).

## Numerical discovery, optional

[Search](search.py) iterates sampled semidefinite programs with fresh constraints at estimated peaks. It writes a new NPZ file at each step. The final meshes and solutions are included. Run the following to solve once on each final mesh with NumPy, SciPy, CVXPY and CVXOPT.

~~~sh
g++ -O3 -march=native -ffast-math -fPIC -shared ../search/collide.cc -o ../search/collide.so
export PYTHONPATH=../search:../../../solo16:../../../solo16/translates/search
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export AXIS=6 TOL=2e-6 RAY=3e-7
REPLAY=choice TL=4e-5 AG=4e-7 python -B search.py 7 6 55 6 try1
REPLAY=half TL=1e-5 AG=2e-7 LEVEL=.5 python -B search.py 8 6 55 5 try2
python -B export.py try1.npz try1.json
python -B export.py try2.npz try2.json
cmp try1.json single.json
cmp try2.json half.json
~~~

Both comparisons gave identical files here. A different numerical environment may give other coefficients. For a new search, omit REPLAY, set IT to the number of iterations, and optionally pass INIT=choice or INIT=half for an initial mesh. POLISH=1 enables local optimization of additional triangle tests. Test any new integer arrays with the exact checker.
