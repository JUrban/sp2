# Local stability on any eight phases

[Ten-page proof](edges.pdf) · [LaTeX](edges.tex) · [First experiment](plan.md) · [Earlier eight-label result](../joint/README.md)

A phase is a translate of Barnes–Wall of minimum length two in its reciprocal grid. Theorem 1 proves stability on **any eight phases**, including the last 84 binary types. At periodic equality all squared distances are even and all translations by twice Barnes–Wall are periods. The proof actually needs only simultaneous equality in finitely many local counts. No periodicity is assumed in that implication.

* On a fixed grid the sharp bound now holds with **nine phases in each sufficiently large ball**, with the labels allowed to change. The earlier options of a common even receiver or [admissible ten-element lists](../joint/more/README.md) remain available. The mismatch estimate applies at eight.
* The [moving-grid result](../../../../glue/moving/moving.pdf) now allows any eight phases at each site. This permits small errors with a grid placement chosen separately at each site. The radius and tolerance are existential. The bound without structural assumptions is unchanged.

## Why the two counts work together

1. A pair at squared distance five can lie in a full midpoint window. Requiring compatible completions in several windows excludes 118,236 of 118,242 normalized tasks. In the last six the conflict appears in windows with only one of the marked sites. Every such pair costs at least one unit in a nearby window.
2. That loss pays for any overload of a second count using the two shortest shells at a grid site. This gives symmetric tests valid even in the presence of pairs at five.
3. For each phase try a receiver where all labels even to that phase are even to the receiver. In an ordinary full mixed count the outer population would have to be both a multiple of twelve at most 24 and a multiple of sixteen. A projection estimate suffices in the exceptional cases used here. Thus the inner sites come in opposite pairs and their frame gives periods. At most two phases remain without a frame, and the difference of two full counts treats those.
4. The earlier [rank program](../joint/rank.cpp) tests 70 new normalized jobs. All 142,213,120 matrices have full rank over both finite fields, proving the smaller periods.

## Verification

Run the following here with Bash, Python 3.10+ and C++20 with OpenMP. Omitting `CHECK=1` skips the undefined-behavior checks of the first program and the second prime of the last one.

~~~sh
CHECK=1 OMP_NUM_THREADS=12 bash replay.sh
CHECK=1 OMP_NUM_THREADS=12 bash spectra.sh
~~~

[Pair generation](cases.py) · [Simultaneous windows](join.cpp) · [Last cases](finish.py) · [Log](finish.log) · [Frame periods](periods.py) · [Spectral log](spectra.log). Replay reads [the verified list](../joint/open8), reproduced by `../joint/replay.sh`. The two prime runs share implementation. These are internal checks of research drafts.

The proof also uses the [midpoint theorem](../../eight/nomate/README.md), [isometries](../../eight/finish/unitwindow.pdf), [signed-axis identity](../../../../../sparsegrid/halves/README.md), [mixed inequality](../../../../../sparsegrid/halves/one/README.md), [frame lemma](../../../../../sparsegrid/even/even.pdf), [doubled period cell](../../../../../sparsegrid/torus.pdf) and [gluing](../../../../glue/gluing.pdf).
