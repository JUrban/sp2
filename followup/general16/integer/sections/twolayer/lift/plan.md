# Testing the Fourier problem on $H^2$

January 1, 05:53 UTC. $H=D_8^*$. Normalize the smallest distance to two. The exact target is score 64, equivalent to centre density $1/16$ in this grid.

## Checked results

* [check.py](check.py) uses integer arithmetic to give two-sided bounds for the original signed-support sum-of-squares programs at levels two through nine. Run **python3 check.py** in this directory. The old level-six solver warning mattered. Its value lies in $[63.98858538,63.98858970]$. Level eight gives a density bound at most $1.00011768$ times Barnes–Wall without any periodicity assumption on the subset.
* Merely increasing that cutoff never gets to 64. The atoms all occur by level 16. Even allowing any nonnegative polynomial whose displacements have coordinates of magnitude at most two gives score at most 63.9969323216. Run **python3 separate.py** to check 1,485 rational inequalities for [33 frequencies](support.txt). The proof bypasses numerical SDP and derivative conditions. The gap applies to that proof method. It gives no denser packing.
* [distance.py](distance.py) and [ball12.txt](ball12.txt) cover every displacement through squared length 12, including some absent from the box. Score at most 63.9982193220. The box witness alone failed on $(3,1)$ at squared length 10.

## Search

1. Test larger supports directly. [twelve.py](twelve.py) gives numerical candidates for the union of possible Fourier and displacement supports at equality on $(H/2D_8)^2$. Vanishing and second derivatives there are useful for a search that deliberately targets sharpness. An initial obstruction obtained by imposing minimum curvature at the origin was in error. The origin has the prescribed value 64, so that extra inequality was removed in the code before committing. The three checks above do not use the face search.
2. On the allowed face, optimize the minimum margin in the Hessians and sampled inequalities using [allface.py](allface.py). Test candidates independently on a larger product grid, then via continuous minimization [exchange.py](exchange.py). At squared length 18 a positive margin on a grid turned negative on adding the continuous tests. Results here are diagnostics. For a proof, positivity needs the entire torus. Larger SOS blocks may help, as may a proof of positivity by symmetry and polynomial subdivision.
3. Keep the four local overload configurations as periodic tests. Plan to check average costs and distinguish which of the grids they belong to. Then use the one-grid theorem on the complementary bands as a structural input to the exceptional five-point caps.
