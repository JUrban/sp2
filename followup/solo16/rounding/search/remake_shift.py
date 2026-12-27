"""Reproduce the two polynomials in the shifted Poisson test."""
import json
from pathlib import Path
from shift_search import model
f,g=model(.75,.8,27,n=2100,h=.1875)
scale=10**11
ans={k:[round(float(x)*scale) for x in v] for k,v in [('f',f),('g',g)]}
ans['scale']=scale
Path('remade-shift.json').write_text(json.dumps(ans,indent=1)+'\n')
