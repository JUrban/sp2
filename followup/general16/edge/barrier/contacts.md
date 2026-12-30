# Why moving the triangle payments still needs more geometry

[All-degree relaxation](barrier.pdf) · [Local obstruction and weights](../../response/response.pdf) · [Certificate](contact.json)

Consider nonnegative allocations of the weighted triangle count
in Section 5 of the second paper. The allocation may depend on the
three lengths and the chosen corner and must respect permutations.
An equilateral contact triangle of squared sides $4,4,4$ contributes
six in total and two at each of its three vertices. Thus a proof at
each center that bounds the received amount by 280 times the incident
base mass would imply the following **contact sphere inequality**.
For any center with $n$ neighbors, all at squared radius four, the
number of ordered touching pairs among those neighbors is at most
$280n$. Indeed one may retain just these points and the center. All
other payments are nonnegative. It does not matter how the payments
for nonequilateral triangles are moved.

**Observation.** The all-degree constraints of Section 2 of the first
paper cannot prove even the averaged contact sphere inequality
$T(4,4,4)\le280X_4$, even if one adds $X_4=4320$ and the new contact
edge bound $T(4,4,4)\le533X_4$. Here $T(a,b,c)$ is the ordered
triangle mass of that paper.

To see this take the contact certificate, whose $X_4$ and $T(4,4,4)$
are respectively $64433495003/10^7$ and $29220139600154/10^7$.
Multiply **all** its masses by $4320\cdot10^7/64433495003$. This
is a convex combination with the zero configuration. All the matrix
inequalities are affine, including the upper left entry one in the
bordered center matrix. All support implications are preserved under
positive rescaling. The resulting exact ratio is

$$
 \frac{T(4,4,4)}{X_4}=\frac{29220139600154}{64433495003}
 \ \in (453.493,453.494).
$$

This is compatible with the bound 533. The individual shell bound
6999 would not separate the array by the additional scalar inequality
$X_4\le6999$, either. This argument leaves open the use of integer
restrictions, higher moments of the degree, stronger consistency
conditions for fixed-size codes and additional marked-point tests.
In particular $X_4=4320$ fixes only a first moment. This calculation
gives no packing, and says nothing about the validity of the actual
global mean inequality.

From this directory the two exact checks are

~~~sh
set -eo pipefail
python -ISB test.py contact.json 3 | diff -u contact.log -
python -IB cross.py contact.json 3 | diff -u contact-cross.log -
~~~

The second uses python-flint.
