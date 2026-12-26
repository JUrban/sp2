# The sharp five-dimensional regular triangle threshold is 17

Use separation $\sqrt2$ and the definitions in the [triangle theorem](../a11/triangle.md). That theorem proves sufficiency at defect degree $17$. Here is failure of lattice containment at degree **18**, even among saturated periodic packings containing arbitrarily large finite patches of regular sites. In particular neither degree 18 nor degree 19 suffices. This answers the five-dimensional question for **containment**. The construction has density strictly below that of the lattice.

## One change to the checkerboard

Write $e_i$ for the five unit coordinate vectors. Start with
$$
 L=\{z\in\mathbb Z^5:\textstyle\sum z_i\text{ odd}\},
 \qquad C=\{\pm e_i:1\le i\le 5\}.
$$
Remove $C$ and insert the origin, the [ten-site deletion](../a11/sharp.md) in translated coordinates. Every remaining lattice site has squared norm at least three. In particular the origin is a defect of degree zero. Squared distance three occurs, so this packing cannot be contained in an isometric copy of the even lattice $D_5$.

The original lattice had exactly the 40 contacts $R=\{\pm e_i\pm e_j:i<j\}$ at every site. Remaining sites losing any contacts are defects, and all others are regular. Their possible types up to signed permutation are $u=(1,1,1,0,0)$ and $v=(2,1,0,0,0)$, as seen by adding one root to an element of $C$.

| Site type | Number of sites | Contacts lost | Contacts of type $u$ | Contacts of type $v$ | Defect degree |
|---|---:|---:|---:|---:|---:|
| $u$ | 80 | 3 | 12 | 6 | 18 |
| $v$ | 80 | 1 | 6 | 7 | 13 |

At $u$, decreasing two ones gives a loss. Moving a one to a zero coordinate with either sign gives another $u$, and increasing one of the ones while decreasing another gives $v$. At $v$, decreasing both nonzero entries gives a loss. Decreasing the two while turning a zero into a signed one gives $u$. Moving the one to a zero coordinate with either sign, or swapping the two and the one, gives $v$. All other steps leave the defect set. The optional [enumeration](triangle.py) checks this table.

## Periodicity and saturation

Repeat the change at all points of $M\mathbb Z^5$ for any even integer $M\ge20$. The changes cannot interfere since every affected site is at distance at most $\sqrt5$ from its change center. The original regular triangle at $9e_1,9e_1+e_2+e_3,9e_1+e_2+e_4$ remains. Taking $M$ arbitrarily large accommodates any prescribed finite lattice patch and its full stars elsewhere in a period.

Suppose an insertion $x$ were possible. A nearest original lattice point is at distance at most $\sqrt{5/4}$ by the [cell bound](../../geometry/root-cells.md), so must be deleted. Translate its change center to zero and arrange the coordinates of $x$ by a signed permutation as $a\ge b\ge c\ge d\ge e\ge0$. We may take the nearest deleted site to be $e_1$. The points $u$ and $v$ above are still present. Comparing distances to $e_1,u,v$ gives
$$
 b+c\le 1,\qquad a+b\le 2.
$$
In particular $c\le1/2$. For $a>1$,
$$
 \|x-v\|^2=(2-a)^2+(1-b)^2+c^2+d^2+e^2
 <1+(1-c)^2+3c^2\le2.
$$
For $a\le1$, separation from the origin gives $2\le\|x\|^2\le 1+4b^2$, hence $a\ge b\ge1/2$. Now
$$
 \|x-u\|^2\le 1/4+1/4+(1-c)^2+2c^2\le 3/2 .
$$
Both cases contradict separation. Thus the examples are saturated.

In fact the defect degrees above are unchanged if one counts neighbors within $3/2$. No new such pairs occur. This does not obstruct the upper density claim at small tolerance, since this construction loses nine sites per period.
