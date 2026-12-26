# A tight half-grid example for the hybrid rule

Use the full [gap-dependent selection](../../a46/extended.md). For points in the half-grid, label each shift by the seven parity bits of twice its coordinates, and a final bit for the parity of the sum of residual integers after reducing the shift to zeroes and halves. Let $U$ be the full set of seven positions, and $L$ any three of them. Consider this finite star.

| Position | Seven-bit support | Final bit |
|---|---|---|
| $p=(0,0)$ | empty | 0 |
| $(\pm1,0)$ | empty | 1 |
| $(\pm1/2,0)$ | $U$ | 0 on the right, 1 on the left |
| $(0,\pm1)$ | $U\setminus L$ | 0 |
| $(\pm1/2,\pm1)$ | $L$ | 0 on the right, 1 on the left |

For equal seven-bit supports the minimum planar square is one for unlike final bits and two otherwise. For supports differing in $k>0$ positions it is $2-k/4$. Directly all pairs meet these conditions. Only the two unit horizontal sites are selected with $p$ inside radius $\sqrt2$.

In the first quadrant put $z=(x,y)$. The right unit site enforces $x\le1/2$. For $x+2y>5/4$ the diagonal site $(1/2,1)$ beats $p$. At least one of $(1/2,0)$ and $(0,1)$ also does, and both are unselected with that diagonal site. For $x+2y<5/4$ neither upper diagonal beats $p$, and the two latter witnesses cannot both beat $p$. Thus the retained set here is exactly
$$
 0\le x\le1/2,\qquad 0\le y\le5/8-x/2
$$
up to boundaries. Its vertices lie in the radius-$5/8$ disk. Its area is $1/4$. By symmetry the total is one.

Consequently even a modest uniform reduction of the test radius below $5/8$ fails here. The example is also a warning about summing individual pair losses, since some loss regions overlap with positive area.
