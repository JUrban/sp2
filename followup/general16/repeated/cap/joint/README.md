# Opposite diagonals in dimension sixteen

**[Proof](diagonals.pdf) · [LaTeX](diagonals.tex) · [Certificate](sixcap.json) · [Research notes](plan.md)**

Pack unit balls. Assume every distinct squared distance belongs to

$$
 \{4\}\cup[6,8]\cup[10,12]\cup[14,16]\cup\cdots.
$$

At each center take its touching neighbors. For each of these take the cap consisting of the others at squared distance at least fourteen from it. **If every cap has at most six members, the upper uniform number density is at most $1/16$, sharp.** At periodic equality every squared distance is even. This permits an entire six-clique, a step past the [previous geometric test](../degree/README.md). Equivalently one can exclude seven mutually touching members since at sizes seven and eight they necessarily all touch. No cap can be larger than eight. The earlier criterion involving fractional parts still covers some cases with larger caps.

It is enough to count on average. Five caps of sizes zero or two through five, or size six with a missing contact among the members, pay for two seven-member caps or one eight-member cap. Here the number counted is the total over directed contacts, allowing a boundary error of lower order in the volume. A size-one cap might be an opposite, so cannot generally be counted among the five.

The proof uses four centers, including the center of the contact sphere. A squared distance $s\in(6,8)$ might occur in many contact spheres. If so, its shared neighbors must make many contacts among themselves. Counting these from either diagonal gives a correction to the angular price in terms of **triples** of neighbors. We found a rational combination of the projected harmonic inequalities through degree five that uses this correction, and certified the signs on continuous boxes. The two checkers use different polynomials for the computation of the zonal kernels, different subdivisions, and different methods to verify signs.

The full problem under the displayed bands and the general packing problem remain open. Equation (10.3) of the paper gives a signed estimate under just the displayed bands. This draft and the analytic inputs should be reviewed independently.

## Verification

Run the following with assertions enabled in this directory.

~~~sh
set -eo pipefail
python3 -SB bounds.py | diff -u bounds.log -
python3 -SB boxes.py sixcap.json | diff -u boxes.log -
python3 -SB exchange.py | diff -u exchange.log -
python3 -B second.py | diff -u second.log -
~~~

* [Cap and modular price estimates](bounds.py) · [Log](bounds.log). Uses the tangent from [the earlier paper on chains](../../../defect/interpolate/full/even/quad/reverse/split/README.md).
* [Integer polynomial construction](law.py) and [Bernstein tests](boxes.py) · [Log](boxes.log). The first three commands use Python's standard library. The numerical search and its software are unnecessary.
* [Exchange of counts](exchange.py) · [Log](exchange.log). Verifies the two projected cap sizes, 5600 and the price bounds for single rows.
* [Independent calculation](second.py) · [Log](second.log). Uses python-flint for rational polynomial algebra and positive definite matrix checks. It builds the polynomials in the power basis and maps boxes to the positive orthant, splitting at two fifths. This checks the matrix and continuum signs independently of the first program. It does not check the analytic input or the reasoning turning the inequalities into the theorem.

The [replay script](replay.sh) includes the four commands and runs the arithmetic checks for the three analytic inputs. The search programs are described in [the plan](plan.md).
