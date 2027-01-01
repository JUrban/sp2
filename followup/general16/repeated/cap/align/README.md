# A binary rank test for a 16-dimensional contact sphere

**[Proof](tenlabels.pdf) · [LaTeX](tenlabels.tex) · [Plans and discarded approaches](plan.md)**

Consider the neighbors touching one unit ball. Suppose all the squared distances between them are even integers or seven. Join two at squared distance seven. If the adjacency matrix has rank at most ten over the binary field, the number of neighbors is at most

$$
                 4310.8315776 + 0.11860365 p,
$$

where $p$ counts the points with opposites, two per opposite pair. In particular with no opposites the bound is **4310** and up to 76 points with opposites the bound is **4319**. This handles the [eight-member cap model](../README.md) at binary rank ten, even though its numerical relaxation allows over 4553. Ranks twelve, fourteen and sixteen can still escape the test. The method has no control here over other nonintegral products.

The proof combines two angular inequalities with a Walsh matrix and the dimensions of the affine spans of the classes of identical rows. The new input in dimension five has an exact optimum. On a sphere of squared radius below $7/2$, a set spanning the affine five-space with even squared distances at least four has **at most twenty points**. The weight-three binary words of length six, centered and scaled, attain it.

Page seven gives a conditional application to packing density and a separate geometric observation on caps of size eight. The rank test does not give a new bound on general sphere packing density.

## Verification

Run the following here with Bash, Python 3.10 or later and g++ with C++20. No numerical search or extra Python packages are needed.

~~~sh
bash replay.sh
~~~

* The [first enumeration](sections.cpp) and [second enumeration](alternate.cpp) start from different bases. The [first log](sections.log) counts graphs by squared diameter, the [second](alternate.log) starts with maximal determinants and reports the total. Either test suffices for the bound of twenty.
* The [price test](pay.py) and [second implementation](audit_prices.py) check 865616 unordered case pairs and 1730204 ordered pairs respectively. See [the log](pay.log) and [the alternate log](audit_prices.log). The latter uses outward rounding. Its class list and angular estimates are taken from the independent audit of [the preceding rank paper](../../../defect/interpolate/full/even/quad/reverse/rank/sums/README.md).
* The [script](replay.sh) includes the four arithmetic checks in that preceding paper. The analytic input to the optional density application is [the modular comparison](../../../defect/interpolate/full/even/quad/reverse/README.md). These are research drafts. The scripts check the arithmetic, leaving the arguments to independent review.
