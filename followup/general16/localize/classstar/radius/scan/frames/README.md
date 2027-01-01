# Exact contact completions on the reciprocal grid

[Paper](array16.pdf) · [LaTeX](array16.tex) · [Integer check](frames.cpp) · [Log](frames.log) · [Changed traversal](reverse.patch) · [Second log](reverse.log)

Fix two root phases whose sum is a phase with shortest squared norm three. Their signed frames form an array of 512 outer sites. Select separated roots comprising $p$ rows and $q$ columns, then retain **all** the outer sites of this phase compatible with the selection. Contacts can use arbitrary phases.

* With both sides selected the exact contact maximum is $p(16-q)(15-q)/2+q(16-p)(15-p)/2$. Pages 1–5 prove this by hand. This covers all ten [earlier computations](../README.md), as well as the unbalanced choice of one row and sixteen columns.
* With only rows selected the maximum is $120p$ through fifteen. The statement through eight follows on pages 6–8 by hand. The computer-assisted proof on pages 9–13 covers all fifteen. With sixteen rows, 1,936 contacts can occur. Page 13 gives the short construction in the same coordinates. See also the [fractional coloring obstruction](../split/README.md).

The essential requirement is that all allowed entries in the specified outer phase are present. The results are local and leave arbitrary grid packing density open.

## Replay

The C++20 program needs no other input and no external libraries. Keep assertions enabled. Use a shell with pipeline error checking. The two runs here took under one minute together. The second uses a different order and tie breaks while retaining the same mathematical reduction.

~~~sh
set -eo pipefail
tmpdir=$(mktemp -d)
g++ -std=c++20 -O3 -march=native -Wall -Wextra frames.cpp -o "$tmpdir/frames"
"$tmpdir/frames" | diff -u frames.log -
patch -o "$tmpdir/reverse.cpp" frames.cpp < reverse.patch
g++ -std=c++20 -O3 -march=native -D_GLIBCXX_ASSERTIONS "$tmpdir/reverse.cpp" -o "$tmpdir/reverse"
"$tmpdir/reverse" | diff -u reverse.log -
~~~

The main checks are as follows.

| Code | Mathematical task |
|---|---|
| `enumerate`, `reduce_forms` | Generate all exceptional forms and verify symmetry generators against every crossing. |
| `Sweep` | Cover all 346,104 ways of adding seven rows for each pivot. Transformation witnesses are products along actual orbit paths. |
| `Check` | Verify loss assignments by matching, split on incompatible forms and enumerate the residual subsets. |
| `Candidates`, `subset_ok` | Try every forced replacement, count missing choices and disjoint conflicts, and refine losses on individual entries. |
| `BasisSearch` | Check the local budget of page 9 by grouping the possible roots into fifteen classes. |

The primary run explores 110,292 nodes for the second pivot. The reversed run explores 101,908. Each checks 518,608 distinct subsets on the residual boards, with 7,834 requiring the local refinement. The source checks exact integers throughout. The proof and program are research drafts awaiting external review.
