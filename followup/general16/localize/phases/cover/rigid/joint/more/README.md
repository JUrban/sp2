# Midpoint spectra and ten local phases

[Seven-page draft](mid9.pdf) · [TeX](mid9.tex) · [The eight-phase argument](../README.md) · [Gluing](../../../../../glue/gluing.pdf) · [Moving neighborhoods](../../../../../glue/moving/moving.pdf)

**Theorem 5 on page 5** is the strongest version. Fix a Barnes–Wall lattice B with minimum distance two and the reciprocal grid G. For nine labels the proof gives stability whenever there is an even receiver or a marked receiver whose matrix (2.1) is positive definite. The conditions require just the labels in G/B. Stability forces periods 2B and even squared distances if the counts are all tight, without assuming periodicity.

At ten labels in a sufficiently large ball, require every nine-subset to pass this test. Then the sharp bound holds even when different balls use different labels. The options on fewer labels and on the 136-label sets in Corollary 2 also remain available. **Over 97.24 percent** of ten-subsets of the binary space qualify. These percentages count label sets. Dense packings may favor exceptions. The unrestricted Euclidean problem remains open.

## Replay

The scripts require Bash, Python 3.10+ and a C++20 compiler with OpenMP. All inputs to the new computations are present. Both scripts work in fresh temporary directories. The orbit program is copied from the eleven-phase proof.

~~~sh
OMP_NUM_THREADS=12 bash replay.sh
OMP_NUM_THREADS=12 bash extend.sh
~~~

* The first script checks the common spectrum table with two primes using [support.cpp](support.cpp). It rebuilds representatives with [orbits.cpp](orbits.cpp) and checks the [enumeration](nine.py), [log](nine.log) and [list left after the first proof](open9). This suffices for over 95.66 percent of the ten-subsets.
* The longer extension checks the 721 entries tagged `residual` in that list. It generates normalized jobs and the allowed supports with [tasks.py](tasks.py). [The first pass](fast.cpp) tests 3,069,771,776 matrices over the field of order 257. It uses 72 orientations as needed, then restricts the allowed columns and frequencies. The [first log](fast.log) records the remaining 2,880 frequencies in five jobs. The script passes precisely these job numbers to the [last checker](finish9.cpp), which revisits all their frequencies with the extra marked equations. The [second log](finish.log) accounts for every one. The second script expects the checked `open9` from the first stage.
* After both passes the unresolved part of `open9` has 2,920 representatives tagged `no-mark` and six tagged `no-positive`. Each line includes the orbit size and nine labels in the encoding of the paper. These are outstanding cases for stability. Global sharp density for any fixed set of eleven phases was proved separately.

The checks share code and need independent review. Earlier inputs include the [selected receiver count](../../../phasecover.pdf), the [seven-phase lemmas](../../sevenfull.pdf), the [midpoint geometry](../../../eight/nomate/README.md), the [orbit orientation argument](../../../eight/finish/unitwindow.pdf), the [doubled period cell](../../../../../../sparsegrid/torus.pdf) and the [even phases](../../../../../../sparsegrid/even/README.md). The proofs apply to grid subsets and to the stated conditional extensions.
