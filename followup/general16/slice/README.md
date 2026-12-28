# Can we count one mixed slice at a time?

[Direct check](mixed.py) · [Output](mixed.log) · [Second calculation](cross.py) · [Output](cross.log)

The [four-step problem](../quarter/quarter.pdf) asks for at most $2^{20}$ occupied classes in $(\mathbb Z/4)^{16}$ with squared grid distance at least eight. In fifteen coordinates partition the four positions into the pairs $\{0,1\}$ and $\{2,3\}$. This gives $2^{15}$ parts isometric to $(\mathbb Z/4)\times\{0,1\}^{15}$. A bound of 32 on the size of every such part would suffice. The following example rules that out. It gives no counterexample to the full density bound.

Read each of the following integers as a fifteen-bit binary word, least significant bit first, keeping leading zeros.

~~~text
A = 26214,11565,7710,19275,32640,10965,19635,2040,21165,13515
B = 32488,28095,8843,18265,2022,3084,7731
~~~

Place $(0,a),(1,\bar a)$ for each $a\in A$ and $(2,b),(3,\bar b)$ for $b\in B$, with bars denoting bitwise complement in fifteen bits. Within either list distinct words have Hamming distance eight. Across lists the distribution of distances $4,6,8$ is respectively $12,7,51$. Two lifts of the same word have squared grid distance 16. Lifts of distinct words in one list are at squared grid distance eight. A cross pair at Hamming distance $t$ gives two pairs at squared grid distance $t+4$ and two at $16-t$. Thus all 34 words are admissible. There are exactly 28 pairs at squared grid distance ten.

The first exploratory search erroneously allowed distances greater than eight within a list. A word and the lift of the complement of another can then be too close. The error was found by checking all pairs. The two lists here come from a new search with **equality to eight** within both lists. The first is a punctured subset of the Walsh matrix. The second was selected among all words with allowed distances to that subset by searching for seven mutually orthogonal sign vectors after appending a common coordinate. The stored checks use only the Python standard library.

~~~sh
python -B mixed.py
python -B cross.py
~~~

The example suggests testing whether an excess on a slice needs payments from the pairs of squared grid distance ten, or whether the choice of the free coordinate can compensate for the excess. This latter averaging is a different condition from a bound on one slice.
