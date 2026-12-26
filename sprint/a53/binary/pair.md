# First-order rigidity for a pair of mixed triangles

We use the normalization of the [contact lemma](contacts.md). Assume
the layers have a common translation lattice and that the projected
labels are obtained from shifts within coordinate distance $\epsilon$
of a common translate of $\tfrac12\mathbb Z^7$. Write $e_i$ for the
shift error at site $i$ (after removing a representative of its labeled
half-grid position). These error vectors need not agree across a
binary or parity class.

## Rounding estimates

Write $E=e_i-e_j$, $I$ for the coordinates where the two binary labels
differ, $k=|I|$ and $Z_{ij}$ for the squared planar distance.
For $k>0$ the lower bound is
$$
 Z_{ij}\ \ge\ 2-k/4+(1-2/k)\|E_I\|_1-\|E\|_2^2.
 \tag{1}
$$
Indeed nearest rounding gives internal square
$k/4-\|E_I\|_1+\|E\|_2^2$, and switching the rounding choice on
a coordinate of $I$ with least absolute error costs at most
$2\|E_I\|_1/k$ if parity needs correction.
At $k=0$ the lower bounds, for equal and opposite parity respectively,
are
$$
 2-\|E\|_2^2,\qquad 1+2\|E\|_\infty-\|E\|_2^2.
 \tag{2}
$$
In the second case the excess over one is at least $\|E\|_\infty$
for sufficiently small $\epsilon$.

## Pair comparison

Let $U$ be a triangle near the exact tile $p,s,t$ of the contact
lemma with those labels. Let $V$ be a second triangle, near another
mixed tile, containing the edge $q,r$ with $q$ complementary to
$p,s$ and $r$ complementary to $t$. Assume they approach the relative
positions in that lemma. The third vertex of $V$ is a short neighbor
of $q$ or $r$ with the same binary label and opposite parity.
Here short edges have the limiting square one, and the two other
edges in each triangle have Hamming distance three and limiting
square $5/4$.

For a triangle $U$ put $d_U=\operatorname{area}(U)-1/2$ and
$d_U^+=\max(d_U,0)$, $d_U^-=\max(-d_U,0)$. For every fixed $K$
there is **no** sequence as $\epsilon\to0$ in this relative limit
with
$$
 d_U<0,\qquad d_V^+\le K d_U^-.
$$
This means that if a mixed triangle loses any area, the neighboring
one in the indicated position gains arbitrarily many times as much
for sufficiently small perturbations.

**Proof.** Normalize the short base of $U$ to lie on the horizontal
axis centered at zero with $p$ on the left and $t$ above. By reflection
and swapping the base endpoints assume $r\to(1/2,1)$. Write
$q=(u,v)$ and $r=(1/2+w,1+z)$. Let $m$ be the maximum of

* $|u|,|v|,|w|,|z|$,
* the absolute deviations of all six squared side lengths from their
  limiting values,
* the sup norms of pairwise differences of the shift errors of the
  vertices of the two triangles.

Thus $m\to0$ and $m>0$ since $d_U<0$. By (1)–(2) each squared
length deviation is at least $-O(m^2)$. Area as a function of squared
lengths has strictly positive partial derivatives at $(1,5/4,5/4)$
by Heron's formula. They remain bounded above and bounded away from
zero in a neighborhood. By the mean value formula along a segment,
$d_U^-=O(m^2)$ and so $d_V^+=O(m^2)$. The same bounds on the partial
derivatives force all six squared deviations to be $O(m^2)$.

Consequently $p,s,t$ are at their limiting positions up to $O(m^2)$.
The comparisons at $pq,sq,tr$ use (1) with $k=7$. Their linear parts
in squared distance are $u,-u,w$, respectively. For instance
$|p-q|^2=1/4+u+O(m^2)$. Thus for a common $c>0$ we have

$$
\begin{aligned}
 u&\ge c\|e_p-e_q\|_1-O(m^2),&
 -u&\ge c\|e_s-e_q\|_1-O(m^2),\\
 w&\ge c\|e_t-e_r\|_1-O(m^2).
\end{aligned}
$$

Let $I$ be the three differing bits between $p$ and $t$. At $qt,sr$
the differing bits are $I^c$ and the reference square is one.
Using $c=1/3$ throughout gives
$$
 -2v\ge c\|(e_t-e_q)_{I^c}\|_1-O(m^2),\qquad
 2z\ge c\|(e_s-e_r)_{I^c}\|_1-O(m^2).
$$
But $|q-r|^2=5/4+O(m^2)$ gives
$w-u+2z-2v=O(m^2)$. The first two inequalities force
$u=O(m^2)$. Each of $w,2z,-2v$ is at least $-O(m^2)$ and their
sum is $O(m^2)$, so all are $O(m^2)$. Every norm in the displayed
comparisons is also $O(m^2)$. On $pt$ itself (1) forces
$\|(e_t-e_p)_I\|_1=O(m^2)$. Together with the $pq,qt$ comparisons
this bounds the full norm $\|e_t-e_p\|_1$ by $O(m^2)$.
All shift differences among $p,s,t,q,r$ are now $O(m^2)$, and (2)
on the short edge of $V$ gives the same conclusion for its third
vertex. This proves $m=O(m^2)$, a contradiction.
