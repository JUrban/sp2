# Status of the marked-contact calculation

**The 11.89 density claim has a gap.** The count in [count.py](count.py) and [count_cross.py](count_cross.py) checks the consequences of an unproved bound on lines. The last established cutoff of this approach is [11.942 in the weighted draft](../weighted/README.md).

Let S be a set of points of squared norm four whose inner products on distinct points are in $[-4,-1.945]\cup\{-1,0,1,2\}$. In the link of $v$ take all $x$ with $v\cdot x=2$. Project to $x-v/2$ of squared norm three. The new products are $x\cdot y-1$. In particular $-2$ is possible. The polynomial $t^2(t^2-1)$ for at most 204 lines with products $0,\pm1$ is positive at $-2$. This blocks the proposed incidence inequality. For example $v=2e_1$, $x=e_1+\sqrt3\,e_2$ and $y=e_1-2e_2/\sqrt3+\sqrt{5/3}\,e_3$ realize this issue.

The two marked-direction estimates [heights.py](heights.py) and [heights_cross.py](heights_cross.py) and the polynomial tests [contacts.py](contacts.py) and [contacts_cross.py](contacts_cross.py) are independent of this step. The mixed product bound of 1511 uses the interval with left endpoint $-2/3$ and is unaffected. The numerical search scripts regenerate the two tables.
