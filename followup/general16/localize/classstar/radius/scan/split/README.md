# The entire pointwise line fails on real sets

[Six-page elementary proof](split.pdf) · [LaTeX](split.tex) · [Independent integer test](check.py) · [Output](check.log)

**Every** real weight function on the reciprocal Barnes–Wall grid of total 256 supported through radius two gives at least $12032/12017$ on some separated subset. Signs and angular dependence are unrestricted. A five-row fractional cover of total cost $12017/47$ gives the quantitative obstruction.

The simplest example has 16 sites at squared norm two, 256 at three and 1936 at four. Start with two complementary half-integer masks and add all sixteen signed doubled axes on one half. Its calibrated score is $4320+16s$. The [earlier array](../windows.pdf) gives $4320+135-360s$. These two sets already exclude the whole calibrated line.

This excludes one local proof of sharp density. The argument allows a different inequality in the average, a larger neighborhood, or a method comparing several probes. The full grid problem and general optimality are open.

The proof needs no computation. The optional check uses the Python 3.10+ standard library. Run in this directory.

~~~sh
python3 -ISB check.py | diff -u check.log -
~~~
