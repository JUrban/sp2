# Pairing the equality triangles

Use minimum separation $\sqrt2$ and full parallel $D_7$ layers with a common translation lattice. An internal shift is taken modulo $D_7=\{x\in\mathbb Z^7:\sum x_i\equiv0\pmod2\}$. This local lemma needs only the indicated six sites and their separation constraints. In the [binary assignment](../../a46/hybrid/binary/README.md) an equality triangle can have planar squared sides $1,5/4,5/4$. Individually its area can decrease when the shifts leave the half-grid. There is a companion triangle with which the **sum** is stable.

## Infinitesimal estimate at a half-grid difference

Write shifts as $b_i/2+n_i+u_i$ with $b_i\in\{0,1\}^7$, $n_i\in\mathbb Z^7$, and small vectors $u_i$. For a given pair let $J$ be the set of differing binary coordinates, $k=|J|$ and $u$ the difference of the errors. If $k>0$, the squared internal distance is at most
$$
 k/4-\sum_{j\in J}|u_j|+2\min_{j\in J}|u_j|+\|u\|^2.
 \tag{1}
$$
Indeed in each half-integer coordinate take the closer rounding, changing the choice at a minimum if parity requires. For $k\ge3$ the linear loss is at least $(1-2/k)\sum_{j\in J}|u_j|$. When $k=0$ and the parities of $\sum n_i$ differ, the corresponding upper bound is $1-2\|u\|_\infty+\|u\|^2$ by choosing an odd unit vector. For like parity it is $\|u\|^2$. The lower bound on squared projected distance is two minus the applicable upper bound.

## A six-site theorem

Take any subset $J$ of three of the seven coordinates. Up to adding a common binary word the following are the reference positions and words, with $\mathbf1_S$ the indicator of a subset, $\mathbf1$ the all-ones word.

| Site | Planar position | Binary word |
|---|---|---|
| $A$ | $(-1/2,0)$ | $0$ |
| $B$ | $(1/2,0)$ | $0$ |
| $C$ | $(0,1)$ | $\mathbf1_J$ |
| $E$ | $(0,0)$ | $\mathbf1$ |
| $F$ | $(-1/2,1)$ | $\mathbf1-\mathbf1_J$ |
| $G$ | $(1/2,1)$ | $\mathbf1-\mathbf1_J$ |

Within each of $AB$ and $FG$ take opposite integer parities. The other parity choices are irrelevant. Normalize the actual positions by a planar isometry taking the midpoint of $AB$ to zero and the vector $B-A$ to a positive horizontal vector, with $C$ above the line. Let $\epsilon$ be the maximum of the six planar errors in this normalization and the six norms $\|u_i-u_A\|$. There exist absolute constants $\epsilon_*>0$ and $c_*>0$ such that if $\epsilon\le\epsilon_*$ then
$$
 [ABC]+[EFG]\ \ge\ 1+c_*\epsilon .
 \tag{2}
$$
Here square brackets are unsigned planar area. There is no assumption on points outside the six layers.

**Proof.** Otherwise take a sequence of positive $\epsilon$ tending to zero with the limsup of the ratio $([ABC]+[EFG]-1)/\epsilon$ at most zero. Pass to a subsequence with the same discrete data and limits of all errors divided by $\epsilon$. Denote the planar velocities by a dot and the internal ones by $v_i$, where $v_A=0$.

All six sides of the two triangles have nonnegative first-order changes of squared length by (1) and the opposite-parity bound. Area has strictly positive partial derivatives in the three squared sides at this acute shape by Heron's formula. Hence every one of the six first-order changes vanishes. Therefore $\dot A=\dot B=\dot C=0$ by the normalization, and $\dot E,\dot F,\dot G$ are a common infinitesimal rigid motion. Also $v_B=0$, $v_F=v_G$, and $(v_C)_J=0$.

The opposite first-order changes on the two half-unit edges $AE,BE$ are nonnegative by (1), so the horizontal component of $\dot E$ is zero and $v_E=0$. Applied at the top to $CF,CG$, these changes are also opposite since $\dot F$ and $\dot G$ have the same horizontal component. Thus that component vanishes and $v_C=v_F=v_G$. The rigid motion of $EFG$ now has zero rotational component and is a vertical translation of speed $h$. On $AF$ and $EC$ the changes are $2h$ and $-2h$. Both are nonnegative, so $h=0$. Formula (1) on $AF$ gives $(v_F)_{J^c}=0$. This forces all six internal velocities to vanish. All velocities are now zero, contradicting maximum norm one. Finiteness of the possible words and parities gives uniform constants. $\square$

The bound directly controls every squared-length excess of the two triangles, since in this neighborhood those are $O(\epsilon)$.
