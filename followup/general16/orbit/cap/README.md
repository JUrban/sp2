# How one saturated endpoint constrains the contact shell

[Six-page proof](caps.pdf) · [Source](caps.tex) · [First part](../orbit.pdf) · [Nine squared-distance bands](../README.md)

Consider one center in an arbitrary packing of separation one. Take the $n$ near contacts at squared distance at most 1.00004. Let $H$ count the unordered pairs among them whose squared distance lies outside the nine bands. Let $b$ count other centers at squared distance at least 1.99984 having 30 shared near contacts with this center.

**If $b>0$ then $n\le129+H$.** Take the 30 shared neighbors for any such endpoint. Keep extra neighbors at allowed distances from them. At most 1463 can survive. If they are also at allowed distances from each other, at most **99** can survive. The bound 129 follows on deleting one extra neighbor per offending pair involving one.

For arbitrary neighborhoods,
\[
 b(n-1500)\le4000H,\qquad
 b\le H+\frac{(n-7300)^2}{100}.
\]
The latter inequality gives a linear test on pair and triangle counts because $n^2=n+2\binom n2$. Its proof uses the simpler 1463 bound, independent of the integer matrix computation for 99.

## Verification

Run the following here with standard Python 3 and assertions enabled. Check the [first part](../README.md) as well.

~~~sh
set -eo pipefail
for k in patterns incidence check recheck
do
    python -B "$k.py" | diff -u "$k.log" -
done
~~~

* [Types and possible pairs](patterns.py) gives six types. The [simpler bound](incidence.py) splits them into a binary code and a spherical cap.
* [Integer kernel](matrices.py) and [verification](check.py) use the [integer column vectors](points.json). All 306 relative positions selected up to exchange give a negative kernel. The [second implementation](recheck.py) uses a wider error interval and tests 549 ordered relative positions. Both calculations give exactly the same rational upper bound below 99.54. The latter program takes the six templates and error bounds from the paper and checks the pair reduction and kernel from there.
* The optional [search](search.py) uses NumPy, CVXPY and Clarabel. Run `python -B search.py trial.json` and `python -B check.py trial.json`. The [solver log](search.log) warns about numerical accuracy. The proof uses just the column vectors and the exact inequalities. The first calculation of the pair error omitted the norm factor $1/(1-g)$. Commit `ee4cd18` corrected that and widened the second calculation further. The number of positions in the first test stayed at 306. The same integer kernel passes both tests after the correction.

## Application to two numerical fits

Run `python -B diagnostic.py` with NumPy for the [numerical diagnostic](diagnostic.log). For the window of squared distances $[1.99984,2.0018]$ let $N$ count the endpoints and $I$ the sum of their shared near contact counts. Since every endpoint outside the saturated set has at most 29 shared near contacts, we need
\[
  \mathbb E(I-29N) \le \mathbb E b
   \le \mathbb E\big[H+(n-7300)^2/100\big].
\]
The test decodes the dual multipliers on the stored grids as candidate average counts. Each small triangle with three near edges gives three choices of apex. For two near edges and one longer edge only the apex opposite the long edge counts. Each triangle with that edge in the window contributes twice to $I$, once at each long-edge endpoint. For $N$ use the radial multipliers plus the two oriented shares from the long-triangle inequalities. The [script](diagnostic.py) undoes the row scalings and common taper factors of the two searches.

| Numerical fit | Mean $n$ | Mean $H$ | Left side | Right side |
|---|---:|---:|---:|---:|
| [Trace](../../trace/README.md) | 7312.12 | 535.14 | 171362.27 | 540.30 |
| [Overlap](../../overlap/README.md) | 7259.57 | 55676.47 | 165327.97 | 60880.19 |

The decoded counts fail this test by large margins. In the first fit the dominant window distance is about 2.000242. The simpler projection test already limits this particular distance to 16 shared near contacts. Moving these masses to 2 while preserving the displayed counts would still fail the test. The diagnostic uses floating point. A revised fit could change its distances or counts. No new density bound follows directly from this comparison.
