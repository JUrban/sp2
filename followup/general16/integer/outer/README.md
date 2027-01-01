# Local counts on the sphere of squared radius three

A [short proof](moments.md) gives at most 671 points in sixteen dimensions with all squared chords integers at least four. The [triangle experiment](triangle.log) explains why that particular obstruction is unlikely to resolve the problem by itself. A separate [angular test](axis.log) fixes $k$ antipodal pairs of perpendicular axes on the second shell. It assumes every point on the third has odd squared distances to **none** of those axes. The two columns of upper estimates are for even squared chords among third-shell points, then arbitrary integer ones. The simple product test on signs and a sphere leaves a large gap at eight axes, a case needed in the [grid problem](../cube/plan.md).

## Two copies of E8

On $(E_8\oplus E_8)/\sqrt2$ we can use the full Weyl symmetry of the two factors. The [test](ewtest.py) uses the [ordered pair orbits](ew.py) on the first shells in each factor. It optimizes a weighted count from a positive semidefinite entrywise nonnegative matrix indexed by sites, with zeros on conflicts. For a selection take its indicator outer product divided by its total weight, then average under the group. The trace paired with the weights is one and evaluation on the weight vector gives the total weight. The 98 orbitals in one block are reduced by the [same method](../cube/search/README.md) as in the two-mask search.

[Estimates](ew.log) are about 657.49 for the third shell alone, or 512.00 if squared chords are even. For the weighted count $16m_2+m_3$ on the second and third shells together the test allows a value as high as 789.69, or 630.05 under evenness. These are exploratory solver outputs.

A [separate enumeration](witness.py) for the extended Hamming construction in the [two-mask plan](../cube/plan.md) gives the following [distribution](witness.log) over all 4096 cosets of the construction. List the half positions by a mask of length sixteen and the integer parts by their extended Hamming syndrome. Addition of the all-halves vector identifies two states because adding one on the support of the mask gives the binary carry. The script generates the four shells by half position masks in the two length-eight Hamming codes. A coordinate at a half position normally has magnitude one half. At most one may have magnitude three halves. Integer positions have magnitude at most one.

| Number | At the site | First shell | Second shell | Third shell |
|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 0 |
| 240 | 0 | 2 | 0 | 280 |
| 135 | 0 | 0 | 32 | 0 |
| 3600 | 0 | 0 | 16 | 256 |
| 120 | 0 | 0 | 0 | 512 |

All rows meet $512m_0+116m_1+16m_2+m_3=512$. The intended bound is on the **average**. Often a pair selected on one sphere is also seen on many spheres of other radii. See the [next test](census/plan.md).

## Running the tests

Use Python 3, with NumPy, SciPy, CVXPY and Clarabel for the numerical tests. The census of the example uses only the standard library.

~~~sh
python3 -B witness.py
python3 -B triangle.py
python3 -B axis.py
python3 -B ewtest.py
~~~
