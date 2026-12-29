# A sharp density bound with 928 parity classes

[Six-page proof](flow.pdf) · [LaTeX](flow.tex) · [Research notes](research.md) · [Plan](plan.md)

Use all integer sites in dimension sixteen whose parities form an affine or a bent function of the index in $\mathbb F_2^4$. Equivalently the function's distances to the 32 affine words are all six or ten, or the function itself is affine. There are 928 allowed words. Under squared separation eight the upper number density is **at most $1/4096$, sharp**, with arbitrary occupation of the sites and no period assumption. After scaling the coordinates by $1/\sqrt2$ this gives unit ball density at most $\pi^8/(16\cdot8!)$. It also allows displacements by any fixed distance below $(2-\sqrt3)/2$ on the scaled grid.

* [Page 4](flow.pdf#page=4) gives an explicit finite inequality charging for missing checkerboard neighbors. Each occupied affine site can also rule out nearby bent sites in the absence of local deficits, by [Lemma 5](flow.pdf#page=5).
* At periodic equality either all words are bent or each of the 32 affine words is occupied on exactly one full checkerboard. Both alternatives occur. The argument does not classify the first alternative.
* Two sharp finite problems underlie the proof. In 14 coordinates indexed by $\mathbb F_2^4$ with $0,p$ omitted, take signed four-sets summing to $p$ in their indices. At most **16** have pairwise nonpositive products. In the 15 nonzero indices take signed five-sets of index sum zero. At most **96** have pairwise products at most one.
* The remaining 1120 parity classes in the extended Hamming code, unrestricted occupation of the full reciprocal grid, and the general packing problem remain open here.

## Verification

With GCC and Python 3.10+ on a 64-bit Linux machine, run from this directory

~~~sh
g++ -std=c++20 -O3 -march=native link/check.cc -o /tmp/fourset
/tmp/fourset
gcc -std=c17 -O3 -march=native link/clique.c -o /tmp/candidate
python3 -ISB link/audit.py /tmp/candidate
python3 -ISB test.py
~~~

Compare [first log](link/check.log), [second log](link/audit.log) and [small counts](test.log). The first check uses the rank argument from page 3. The audit regenerates all negative-pair orbits from the four basis elements and also covers the case with products zero and minus one by search. Both use integers. In testing, the 15-clique control caught a missing complement in the audit search. It has been corrected. The two checks were written in the same project and external review is welcome.
**Correction, December 29 at 14:17 UTC.** Two entries in the last row of the signed five-set example on page 2 were transcribed incorrectly. The last two supports are $(7,8,9,10,12)$ and $(7,11,13,14,15)$. The generator in the original check already used these supports. The checker now also reads and compares the six sets printed in the LaTeX source. The upper bounds do not depend on this construction.
