# A two-shell certificate at squared separation eight

[Four-page proof](eight.pdf) · [LaTeX](eight.tex) · [Standard Python check](signs.py) · [Independent full transform](check.cc)

Let $B$ be the Barnes–Wall lattice of minimum length two. An arbitrary subset of $\tfrac12 B$ with periods $2B^*$ at separation two has at most **256 sites per period cell**. The cell volume is 4096. This gives the sharp upper density $\pi^8/(16\cdot8!)$ for unit balls. Equality forces all squared distances to be even. In particular every equality configuration belongs to the [periodic list](../../../solo16/modular.pdf).

In the notation of the [companion torus theorem](../README.md), this is squared separation eight in $G/2L$, where $L=G^*$. The bound for squared separation four in that torus is 65,536. The two results together cover every intermediate lattice $B\subseteq M\subseteq\tfrac12 B$ comparable with $B^*$ when the sites have periods $2M$. Section 5 also allows small changes of the periods and nonperiodic placements.

## Verification

Run the following with assertions enabled in this directory.

~~~sh
python3 -ISB signs.py
g++ -std=c++20 -O3 check.cc -o /tmp/eight-check
/tmp/eight-check
~~~

The [first log](signs.log) counts short lifts and evaluates the shell sums on 1,984 representatives by their signs. The [second log](check.log) evaluates a full integer Fourier transform at all 16,777,216 classes, using about 400 MB. Each proves the sign and the exact identity in Lemma 2. The two histograms agree entry by entry.

The finite argument has no dependence on the computer-assisted lattice optimality result. It leaves unrestricted periods on this grid and general packing open.
