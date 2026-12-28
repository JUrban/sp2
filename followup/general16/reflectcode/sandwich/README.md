# A packing lattice between the periods and span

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
