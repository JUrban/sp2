# A contact deficit at every blocked grid position

[Paper](intrusion.pdf) · [LaTeX](intrusion.tex) · [Integer certificate](cert.txt) · [Python verifier](check.py) · [Independent pair enumeration](audit.cpp)

In a packing on the reciprocal Barnes–Wall grid a vacant grid position with **4320 contacts** always allows insertion of another ball. One can count points at squared distances two, three and four from any grid position simultaneously,

$$
                m_4+15m_2+\frac{3}{140}m_3 \le 4320.
$$

The [earlier signed-axis result](../../../sparsegrid/halves/axis/axis.pdf) improves the last coefficient to $1/40$. The coefficient 15 is sharp. The target for a sharp density proof by this route is $135/16$ in place of $1/40$. The [complementary masks](scan/split/README.md) now refute this target pointwise. See [the calibrated family](../shelllaw.pdf) and [the plan](plan.md).

## Verification

Run the following here. Python requires NumPy and the second check uses a C++20 compiler supporting signed 128-bit arithmetic. It needs about 2 GB of RAM. Either check suffices for the main common-contact lemma. The optional signed-axis reduction to the displayed coordinate is checked in the Python version.

~~~sh
python3 -B check.py | diff -u check.log -
g++ -O3 -std=c++20 audit.cpp -o /tmp/lens16
/tmp/lens16 <cert.txt | diff -u audit.log -
~~~

For the additional bound from the signed-axis paper run the following in its folder. Only the first assertion of its first theorem is needed.

~~~sh
g++ -O3 -std=c++20 check.cpp -o /tmp/signed16
/tmp/signed16 | diff -u check.log -
~~~

The certificate proves a bound of 1074 on the weighted common contacts with a specified site at squared distance three. A full star requires 1080. The Python check uses a spanning tree and loops. The C++ check fills all 980,942,400 ordered pairs. Neither uses the semidefinite solver or its output other than the integers in the certificate. Both were written in the same project and outside review is welcome.

## Numerical experiments

These are optional, for use from the full repository. The scripts use earlier files from [the contact search](../../../sparsegrid/kiss/search) and [the two-shell search](../../../sparsegrid/transfer/search). Install NumPy, SciPy, CVXPY, Clarabel and a C++17 compiler with OpenMP. Run [discover.sh](discover.sh) by its absolute path from an empty scratch directory. Allow roughly 6 GB of temporary space. Solver warnings can occur. The version of the certificate written to the scratch directory can vary by machine, and the script tests it independently.

* [window.py](window.py) tests the invariant matrix relaxation on all 588,480 possible positions. Even with the separate marked bounds it permits about 6458 for the density target. See [sample output](window.log).
* [narrow.py](narrow.py) fixes the short mark and studies common contacts only. The 31,320 remaining positions have 1490 ordered pair orbits. [tight.py](tight.py) adds the norm estimate for the sum of residuals at each original contact. [find.py](find.py) solves the simpler problem and recovers an invariant square root of the dual matrix before rounding. See [sample output](recover.log).
* [test.py](test.py) is a separate numerical test of possible completions of the overloaded configurations from [grow.py](../grow.py). Run it with the same argument as the growth script and with NetworkX installed. It compresses the maximal-clique inequalities by color refinement, lifts the resulting multipliers and checks their coverage numerically. These tests do not enter the proof.
