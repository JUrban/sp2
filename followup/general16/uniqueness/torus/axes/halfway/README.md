# A rotation average can hide a negative square

[Seven-page draft](halfway.pdf) · [LaTeX](halfway.tex) · [Exact check](audit.py) · [Output](audit.log) · [First derivation](plan.md)

The [oriented midpoint search](../README.md) uses squares of pair sums with angular degree at most two at the midpoint. **This whole kind of test, at all distances, cannot certify the Barnes–Wall bound in dimension sixteen.** The proof allows arbitrary radial and midpoint dependence, arbitrary combinations with pair sums of degree up to five at an endpoint, and the full marked tests through six sites. Formal data at **1.001129150390625** times Barnes–Wall pass all of these conditions. This gives no denser packing.

The same formal data in a fixed orientation **fail** a degree-two midpoint test. Averaging the orientation makes all the required covariances positive semidefinite. Scalar midpoint tests miss the obstruction even in a fixed orientation. An independent [degree-ten endpoint test](../tenth/README.md) detects both examples.

### What to check

* Pages 2–4 identify which nonzero frequencies still see negative directions. The first step is the decomposition over the uniform shift. In particular different spatial frequencies with the same label do not give cross terms. For all odd shells the nontrivial residue of the frequency picks out the same line of traceless matrices in a given label. The proof uses the half-sum of two shortest representatives in the dual grid.
* Pages 4–5 condition on the frequency direction under random rotation. The three angular parts have different traces. The signed sums for the first two are on eight integral and eight half-integral coordinates. A single frequency vector need not have the right sign. The average over the shell is essential.
* Pages 5–7 decompose the weights into spherical and harmonic parts. A theta estimate controls all squared norms from 256 on. The first 254 nonempty shells use exact counts.

~~~sh
python3 -ISB audit.py | diff -u audit.log -
python3 -ISB ../tenth/audit.py | diff -u ../tenth/audit.log -
python3 -ISB ../../audit.py | diff -u ../../audit.log -
~~~

Run with Python 3.10+ and assertions enabled. The first script checks the compressed Walsh forms and the two trace bounds. The other scripts check previous calculations used here. None of the checks substitutes for mathematical review.
