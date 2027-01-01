"""Prepare four-orbit version of the exploratory association algebra scripts."""

from pathlib import Path

src = Path(__file__).resolve().parents[3] / "sparsegrid" / "kiss" / "search"


def read(f):
    return (src / f).read_text()


def save(f, s):
    Path(f).write_text(s)


q = read("large.py")
save(
    "large.py",
    """from direct import *
import time
V=np.array([A[0],X[0],P[0],Y[0]])
n=np.array(list(map(len,[A,X,P,Y])))
start=np.r_[0,np.cumsum(n)]
Z=np.vstack((A,X,P,Y))
base=start[:-1]
N=len(Z)

"""
    + q[q.index("if __name__") :],
)
for name in ["modes.py", "getact.py"]:
    save(name, read(name).replace("range(3)", "range(4)").replace("arange(3,", "arange(4,"))
s = (
    read("table.cc")
    .replace("load<int>(5)", "load<int>(6)")
    .replace("L = sizes[4]", "L = sizes[5]")
    .replace("N * 3", "N * 4")
)
s = (
    s[: s.index("      const int off =")]
    + """      int off=0,off2=0;
      for(int l=0;l<t;++l) off+=sizes[l+1];
      for(int l=0;l<s;++l) off2+=sizes[l+1];
"""
    + s[s.index("      for (int i = 0; i < l; i++) {\n        int h = c") :]
)
save("table.cc", s)
