# A packing lattice between the periods and span

[Six-page proof](sandwich.pdf) · [LaTeX](sandwich.tex) · [The limit example](../limit/README.md)

A reader asked if the known equality models all admit the shortcut by a subspace avoiding the labels of vectors shorter than two. The answer is affirmative for the [classified global examples](../../../solo16/equality.md). The lattice produced need not be a subset of the original sites. Its periods include every period of the original set, and it lies inside the additive span of the sites after moving one to zero. This also covers any larger binary labeling of the same model.

In the $D_{16}^+$ construction, one needs a linear extended Hamming code between the translation kernel and the linear span of a perfect code through zero. The [classification](https://arxiv.org/abs/0806.2513) by Östergård and Pottonen counts 2165 extended classes. [Pottonen's public data](https://pottonen.kapsi.fi/codes/) use one representative per line. Our five parity checks per representative are in [checks.txt](checks.txt).

## Verification

Run the following with standard Python and assertions enabled.

~~~sh
curl -fLSs https://pottonen.kapsi.fi/codes/16-2048-4.txt.bz2 -o ext.bz2
python -ISB verify.py ext.bz2
~~~

[Verification log](verify.log). The checker verifies each code after puncturing and computes all its periods by direct translation. It checks the parity tests of the linear code, their validity on all the periods and inclusion of every check valid on the code in their linear span. To repeat the separate search, use the commands below.

~~~sh
python -ISB find.py ext.bz2 > produced.txt
cmp checks.txt produced.txt
~~~

The data file is an external input. SHA-256 digest of the bzip2 file used here is `a68eeeb9b9dced1c7c257ebd596311163c54070e46d51b0abf84dfff563035e0`.
## Checking coverage and repeating the test with punctured codes

The [class check](classes.cc) verifies pairwise inequivalence. In conjunction with the published count of 2165 this checks coverage of the downloaded list. It uses only inequalities of invariants, so equal signatures of inequivalent objects could only make the check harder. The [run](classes.log) resolves six last pairs by marking the coordinate pairs in turn. Use a stack limit of at least 2 MiB.

~~~sh
g++ -std=c++17 -O3 classes.cc -o classes
bzip2 -dc ext.bz2 | ./classes
~~~

The [second test](punctured.cc) uses all 5983 length-15 representatives from the same database. It searches afresh by Walsh transformation and uses none of the parity checks above. It finds four-dimensional spaces of constant nonzero weight eight between the characters taking maximum value and the span of the Fourier support. These inclusions are dual to the required ones. This run is additional validation. The coverage check uses the extended codes.

~~~sh
curl -fLSs https://pottonen.kapsi.fi/codes/15-2048-3.txt.bz2 -o perf.bz2
sha256sum perf.bz2
g++ -std=c++17 -O3 punctured.cc -o punctured
bzip2 -dc perf.bz2 | ./punctured
~~~

[Second log with file digest](punctured.log). All scripts assume the file order and normalization at the cited source. The only external classification result required for the first route is the number of equivalence classes. No part of the proof assumes that a hash distinguishes unequal objects.
