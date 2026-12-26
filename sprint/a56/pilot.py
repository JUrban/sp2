"""Generate radial interpolation pilots using a18's linear program."""
import csv
import json
from pathlib import Path
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
A18 = HERE.parent/'a18'
sys.path.insert(0,str(A18))
import fit

def previous():
    with (HERE.parent/'a06'/'certificates.csv').open() as source:
        return {int(row['dimension']):row['upper'] for row in csv.DictReader(source)}

base_projector = fit.Projector
def projector(n, d, *args):
    fit.ctx.prec = 704 if d > 800 else max(fit.ctx.prec, d)
    return base_projector(n, d, *args)

fit.Projector = projector
fit.HERE = HERE
fit.source_data = lambda n: None
fit.profile_cap = lambda n,source:(None,None,None)
fit.previous = previous

def pilot(n, degree, scale):
    now = time.monotonic
    start = now()
    witness, ratio = fit.fit(n, degree, scale, debug=True, pure=True)
    data = np.load(HERE / 'work' / f'mesh{n}-{degree}.npz')
    points = np.sort(data['points'][data['values'] > -1e-6])
    print("Done",n,degree,ratio,len(points),sum(points>0),now()-start)
    path = HERE / f'pilot-{n}-{degree}.json'
    seed = dict(dimension=n,s0=scale,points=points.tolist())
    path.write_text(json.dumps(seed,indent=2)+'\n')

if __name__ == '__main__':
    pilot(int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]))
