"""Optional rounding of numerical data. Run after fit.py."""
import numpy as np
from pathlib import Path
src=Path(__file__).resolve().parents[3]/'scratch'/'fit1_1.02.npz'
f=np.load(src)
v=np.rint(f['vertices']*1.e8).astype(int).tolist()
t=f['terms'].copy()
t[:,2]*=.999
terms=sorted(np.rint(t*1.e12).astype(int).tolist())
with open("data.py","w") as w:
    print('"""Vertices in units of 10^-8, poles in 10^-12."""',file=w)
    for name,rows in [('vertices',v),('terms',terms)]:
        print(name,'= [',file=w)
        for row in rows:print('   ',tuple(row),',',file=w)
        print(']',file=w)
