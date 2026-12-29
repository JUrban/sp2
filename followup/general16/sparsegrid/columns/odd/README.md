# Why a count at an odd site underpays

This is a test of a particular route to period-free packing on the Hamming grid $H$. Here is an obstruction with four small, realizable local patterns. It applies even to signed weights.

Use the coordinates of the [uniform lifts paper](../columns.pdf) before dividing by $\sqrt2$, and write $e_0$ for the unit vector at index zero. Sum a function over sites of $e_0+H$, of the same number density as $H$. At each of these sites look for centers of a packing on $H$ within squared distance five. Displacements there have odd coordinate sum and index sum zero modulo two. Charge a weight according to type.

| Weight | Displacement | Number per center |
|---|---|---:|
| $u$ | A single sign at zero | 2 |
| $t$ | Three signed positions | 280 |
| $e$ | A sign at zero and a double entry elsewhere | 60 |
| $d$ | Five signed positions including zero | 3360 |
| $y$ | Five signed positions excluding zero | 5376 |

All sums of indices must be zero. These are all the orbits under linear permutations of the binary indices and independent sign changes. A triple is the set of nonzero points in a two-dimensional subspace. The four nonzero indices with weight $d$ are three independent vectors and their sum. With weight $y$ any four of the five indices form a basis, since any dependence would leave one zero index or two equal indices. Thus for an argument with one function supported this close, averaging over these symmetries loses nothing in a uniform local bound.

If the charge received at each site is at most one for every local pattern with squared separation eight, the following inequalities hold.
$$
 u+30e\le1,\qquad 4t+48d\le1,\qquad
 16d+80y\le1,\qquad 4t+24d+32y\le1 .
$$

[The check](check.py) constructs all four examples and tests the membership, counts and distances. For the last it reads [sixty vectors](displacements.txt) found by a local search. For the third it uses five supports from [the five-set proof](../../flow/flow.pdf#page=2) and the extra four-set $\{1,2,4,7\}$. Every example can be used without placing any centers elsewhere. Run with standard Python.

~~~sh
python3 -ISB check.py | diff -u check.log -
~~~

Combining the inequalities with multipliers $(38,658,1008,672)/19$ gives
$$
      2u+280t+60e+3360d+5376y\le 2376/19 < 128 .
$$
The left side is the total sent per center. To prove the sharp fraction $1/128$ by this summation alone requires at least 128. This failure does not apply to a charge supported farther out, to counts sharing information between several sites, or to the separate fifteen-dimensional question at a doubled axis.
