# Can adding the contacts fix the overloaded count?

Work at the origin in $G=B^*$ with no period or phase restriction.
Write $X$ for any separated subset, $m_i$ for the number at squared length $i$.
The endpoint $t=1,b=0$ of [the calibrated family](../shelllaw.pdf) asks for
$$
           15m_2+(135/16)m_3+m_4\le 4320. \tag{R}
$$
This would prove sharp density on the entire grid by averaging. Any violation at $16m_2+m_3>512$ rules out the entire nonnegative radial family through four.

For each of the 4320 original contacts $p$ count inner sites $x$ and outer sites $y$ with product 2 against $p$, and external contacts $d$ with product 3. Their incidence counts are 30, 135 and 8. If these local counts are $m,n,k$ respectively, then $8m+n\le16$ and $k\le8$ by the two separate arguments. The average of $8m+n+2k$ over missing $p$ needs to be at most 16. The individual inequality fails. At $p=2e_0$ take eight $d$ with an entry $3/2$ at zero and half-signs on the seven remaining points of a linear hyperplane, from a punctured Hadamard matrix of order eight with a column flipped to get odd sign parity. Take sixteen $y$ with entry one at zero and a half-sign frame of odd parity supported on the complementary hyperplane. This gives $k=8,n=16$. All cross products are $3/2$.

Test (R) first on the overloaded examples at two and three, completing them to four by exact optimization or upper bounds. Test the invariant semidefinite relaxation with separate cap restrictions. If necessary use a marked short site and analyze forced losses on the adjacent missing contacts. Keep explicit violations and distinguish an obstruction to the proof from one to the inequality.
