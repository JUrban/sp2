# Allowing every non-Hadamard four-axis change

The [incidence theorem](incidence.md), including the height extension, remains valid when its pair test is imposed **only** on

* changes of at least five axes, and
* changes of four axes with relative matrix a Hadamard matrix divided by two on those four axes.

On these Hadamard pairs the bound can even be relaxed to $\operatorname{dist}(x,L+L')^2\le25/72$. In particular no tests are required on four-axis changes of odd denominator. As before this applies to arbitrary configurations of five with no common decomposition.

## Enlarged enumeration

By [the four-space cost theorem](../../a53/four/cost.md), retain price $4/3$ for a four-axis change when a zero entry is forced, and use $36/25$ otherwise. Indeed a Hadamard pair has no zero entries and its allowed price is at most $25/18<36/25$. Otherwise a price exceeding $4/3$ requires a relative matrix of denominator five, with cubic sum generated modulo the first grid by $(1,1,2,2)/5$ up to signed permutation. Each column in that sum is nonintegral since there is no common axis in the residual space, so every entry is nonzero.

The increase over the linear incidence estimate of $r/3$ is at most $8/75$ for each such pair. The exceptional three-space excess is $2/9$ and affects at most six pairs. The total possible increase is at most $6(2/9)+4(8/75)=44/25$. Hence a positive balance requires $3k-h+\ell<18$, giving $4\le k\le8$. The [enumerator](order.cpp) uses units of $1/450$ and gives [these counts](order.log).

| $k$ | Lists | Retained | Positive balance |
|---:|---:|---:|---:|
|4|172417|7108|74|
|5|324643|5043|6|
|6|29532|462|0|
|7|2554|80|0|
|8|40|0|0|

For $k=4$ the same rounding proof works with $a=39/25$ in the cost and loss, since $3-c\ge39/25>3/2$. The [scalar checks](scalar.py) pass, and the 74 positive lists all have balance at most one. All 6,835,972 cut multiset tests exclude the configuration. The single-edge ceiling arguments now have fractional part at least $.06$, and the four-vertex differences are multiples of $1/450$, both adequate for the $420\eta$ allowance at $\eta\le10^{-6}$.

## Five dimensions and coprime denominators

The six $k=5$ lists have balance $46/450$ each. They all consist of one frame $A$, a repeated frame $B$ and another repeated frame $C$. The two frames $B,C$ have two axes in common. A third axis in $B$ is shared with $A$. All remaining lines are private to the three respective frames. These assertions are tested by comparing the bitmask multiset with that description up to relabeling.

If even one $B,C$ pair has ordinary price, the saving $7/18$ suffices. If even one $A,B$ pair can use $4/3$, the saving $8/75=48/450$ suffices. If $A,B$ are a Hadamard pair, both such edges have price at most $25/18$, saving $2(36/25-25/18)=46/450$. This leaves a nonpositive balance, so the usual stretching contradiction applies. Under the extended height hypothesis use the usual $20\eta$ bound on the height loss instead. Otherwise the relative denominators between $A,B$ and $B,C$ are respectively five and three.

In these five dimensions write $L_A,L_B,L_C$ for the cubic integer grids in those frames. Then
$$
 5L_B\subseteq L_A,\qquad 3L_B\subseteq L_C,\qquad
 L_A+L_C=L_A+L_B+L_C
$$
by coprimality. On the axis shared by $A,B$, the projection of $L_B+L_C$ is $(1/3)\mathbb Z$ by the exceptional three-space matrix. First reduce the shift difference of $A,C$ to distance at most $1/6$ in this one component using the sum. Then adjust the other four components using the sum of the residual four-dimensional grids of $A,B$, leaving that component unchanged. Consequently the $A,C$ price is at most
$$
 4(1/6)^2+36/25=349/225.
$$
This saves $52/450$ even on one edge, completing the exclusion. Apart from the Hadamard case these savings leave more than $20\eta$ margin in the height extension.

Run with assertions enabled alongside the scalar and cut checks of [the incidence proof](incidence.md).

~~~sh
taskset -c 0 g++ -std=c++17 -Wall -Wextra -O3 sprint/a60/line/order.cpp -o sprint/a60/line/order
taskset -c 0 sprint/a60/line/order
~~~
