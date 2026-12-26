# A contact lemma with arbitrary relative shifts

A tile is a unit square whose four vertices have the same shift modulo $\mathbb Z^7$, or a triangle of squared sides $1,5/4,5/4$ with base vertices having the same shift modulo $\mathbb Z^7$ and apex differing by three halves. Assume a common internal frame and separation $\sqrt2$. Two such tiles need not initially be on the same translate of the half-grid.

Take a triangular tile $p=(-1/2,0),s=(1/2,0),t=(0,1)$ and its circumcenter $O=(0,3/8)$. If a second tile with disjoint vertices contains $O$, it is the triangle with apex $q=(0,0)$ and base vertices $r_\pm=(\pm1/2,1)$. The shift at $q$ is complementary to $p,s$ and those at $r_\pm$ complementary to $t$, meaning all seven relative coordinates are half-odd. This extends [the binary contact lemma](../../a53/binary/contacts.md).

## Continuous bounds

For any two vertices with rounding sum $S$ use the squared gap lower bound
$$
 h=1-\tfrac12(S-2)_+\in[1/4,1].
$$
For any vertex compared with two sites differing by three halves, the two lower bounds sum to at least $5/4$. This follows from $S_1+S_2\le7-3/2$ and $S_i\le7/2$. In particular $h=1/4$ forces complementation.

Choose a vertex $q=(x,y)$ of the second tile within $R=1/\sqrt2$ of $O$. This is possible by the circumcenter identity in the binary lemma. The following argument holds for **any** such vertex. Set $W=x^2+y^2$ and write $1/4+u$ for the lower bound against $p,s$, where $0\le u\le3/4$. Against $t$ the lower bound is at least $1-u$. Hence
$$
 |x|\le W-u,\qquad
 \tfrac43(W-23/64)\le y\le (W+u)/2,\qquad
 u\le W\le 23/40+3u/5.
$$
For $y\ge0$ this gives
$$
 0\le (W-u)^2+(W+u)^2/4-W .
$$
The right side is convex in $(W,u)$ and strictly negative at all vertices of the indicated trapezoid except $(0,0)$, where it is zero. Indeed at $W=u$ it is $u^2-u$, and at the upper boundary its values for $u=0,3/4$ are both $-207/1280$. Thus $y\le0$, with $W=u=0$ in the equality case. It follows that
$$
 W\le23/64,\qquad |y|\le R-3/8<1/3,\qquad
 u\le W\le W^2+y^2,\qquad W\le (64/123)|y|.
$$
In particular $u<1/4$, so the squared lower bound against $t$ exceeds $3/4$.

## Forcing the second tile

Some vertex $r=(X,Y)$ of the second tile has $|r-t|^2<3/4$. As in the binary lemma, this follows from the circumcenter identity if the tile contains $t$. Otherwise intersect the segment $Ot$ with a boundary edge. If both endpoints had squared distance at least $3/4$, this whole edge would have squared distance at least $3/4-(5/4)/4>25/64$ from $t$, impossible.

Thus $r$ cannot have the shift of $q$ modulo $\mathbb Z^7$. Their tile is mixed, they differ by three halves and $|q-r|^2=5/4$. Comparing $p$ with this pair gives squared lower bound $1-u$ from $r$ to $p,s$. Put $Z=X^2+Y^2$. The comparisons now yield
$$
 |X|\le Z-3/4+u,\qquad
 (Z+1/4)/2<Y\le(Z+3/4)/2.
$$
We claim $Z\ge5/4-2u$. Indeed $Z\ge3/4-u$ and
$$
 0\le (Z-3/4+u)^2+(Z+3/4)^2/4-Z.
$$
At $Z=3/4-u$ the right side is $-3/16+u/4+u^2/4<0$, and at $Z=5/4-2u$ it is $-u+2u^2\le0$. Use convexity in $Z$.

Consequently $Y>1/2$ and $|X|\le|x|+\sqrt{5/4}<3/2$. The equality of the tile edge length gives
$$
 \tfrac54=|q-r|^2\ge Z+W-3(W-u)+|y|
 \ge \tfrac54-2W+u+|y|.
$$
To get strictness for $y<0$, retain the sharper $2Y>3/2-2u$ in place of one. In fact $u\le(64/123)/3<1/5$, so $2Y>11/10>128/123$. Thus $y=W=u=0$ is forced. It follows that $q$ is complementary to $p,s$, and $Z=5/4$. The two upper bounds on $|X|,Y$ are then sharp, giving $r=(\pm1/2,1)$ with squared distance $1/4$ from $t$. This forces complementation to $t$.

Reflect to take $X=1/2$. For the third vertex of the second tile the same final two-circle calculation as in the binary lemma applies. Its horizontal coordinate must be nonpositive since $O$ is in the tile off $qr$. The possibilities are $(-3/5,4/5)$ with the shift class of $q$ and $(-1/2,1)$ with that of $r$. The former has squared gap $2/5$ to $t$, contradicting the lower bound one. This proves the claim.
