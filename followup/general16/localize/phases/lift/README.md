# Windows at midpoints on the reciprocal Barnes–Wall grid

[Eight-page paper](midwindow.pdf) · [LaTeX](midwindow.tex) · [Discovery notes](midpoint.md) · [Four phases forming a plane](../README.md)

A phase here is one of the 256 translates of Barnes–Wall in its reciprocal grid. Use unit balls.

* **Any five phases.** Arbitrary occupation has the sharp center density bound $1/16$, without period assumptions. Pages 2–4 give the proof by hand. Every phase contributes two possible positions to a sphere about the midpoint of two points at squared distance six. Varying the midpoint simultaneously rules out the contact triangles that could overload these windows.
* **A specified pair at squared distance five.** On five phases its frequency is at most ten times the relative density loss. Pages 5–7 give the normalization, the finite certificate and the counting argument. In particular every periodic equality case avoids this distance. Other odd distances are not excluded by this theorem.
* **Four sources, arbitrary targets.** The radius-$\sqrt3$ union about a finite packing on four arbitrary phases contains at least 256 grid points per center. The gain in (6.1) counts pairs at squared distance five, including pairs with sites in the target that would still be available. Such injections are an equivalent target on the full grid by [the union criterion](../../turn/README.md).
* **Forty phases.** Page 5 gives an example for which every nonzero phase difference occurs and one position per phase can be chosen to make all forty conflict pairwise. The larger subspace test on page 8 includes all affine three-spaces. For four-spaces only the nondegenerate plus case is left after also using the even case. A six-element subset can already block every single midpoint type.

The sharp bound is open here for general packings as well as arbitrary occupation of all grid phases. These conditions concern translates within a fixed grid. They are different from bounding the number of sites per period.

## Verification

Run the following in this folder with Python 3.10 or later. The first test uses only the standard library. The next two require NumPy. Rebuild the paper with two passes of pdfLaTeX.

~~~sh
python3 -ISB certify.py | diff -u certify.log -
python3 -B caps.py | diff -u caps.log -
python3 -B scope.py | diff -u scope.log -
~~~

[Independent verifier](certify.py) · [Certificate](rows.jsonl) · [Expected output](certify.log)

For the marked-pair result the verifier checks the ten positions of each window and every compatible pair directly. It then verifies that no simultaneous choices exist with the marked sites. The 454 records cover 2,699,004 choices of three other labels up to a group fixing the unordered marked pair. Of these records 416 require one window, 32 use two, five use three and one uses five. No property of the way these windows were found is needed.

[Sphere construction](geometry.py) · [Geometric audit and forty positions](caps.py) · [Output](caps.log) · [Subspaces](scope.py) · [Output](scope.log)

The geometric audit takes the actual 61,440 offsets, groups them by midpoint type and checks all 48,384,000 triangle signs on translated planes. It prints the forty labels, verifies the difference counts and checks the six-label obstruction. The subspace script checks the number of distinct subspaces enumerated against the Gaussian binomial count.

[Optional discovery](discover.py) uses NumPy and python-sat with Minisat22 on Linux. For example, run **python3 -B discover.py 4 > /tmp/marked-windows.jsonl** to use four processes. Different solver versions can select different infeasible subcollections. To check alternative output, put it in a fresh directory as rows.jsonl with certify.py. A longer list requires revisiting the price in the paper. The large-set exploration in [large.py](large.py), the earlier [cube search](trialcube.py) and the [short two-point trial](plus/tune.py) are numerical or exploratory only.
