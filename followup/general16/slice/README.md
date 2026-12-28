# Can we count one mixed slice at a time?

## A sharp capacity of 40 with all squared lengths divisible by four

[Proof in three pages](forty.pdf) · [Source](forty.tex)

The proof uses the classification of doubly even binary codes of length sixteen and includes an elementary counting proof of the required classification. The maximum drops to 32 if every word occurs with its prescribed complementary partner as in the second construction below. The divisibility condition is used in both upper bounds. The general size question for one slice remains open here.

[Construction and check](forty.py) · [Output](forty.log) · [Second calculation](forty_cross.py) · [Output](forty_cross.log)

With the same slicing as below there are **40 words** on one slice at squared grid distances 8, 12 and 16. The two calculations give 564, 196 and 20 unordered pairs, respectively. In particular removing distance ten cannot give a capacity of 32. The main four-step bound still applies to the whole grid under the divisibility assumption. This shows why local size arguments need more information about overlaps between slices.

~~~sh
python -B forty.py
python -B forty_cross.py
~~~

## An earlier obstruction with complementary pairs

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

Unlike the example with forty words, the two lists here have a prescribed pairing under complementation. This is a more restricted question.
