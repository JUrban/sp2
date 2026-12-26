"""Merge fit_layer outputs into an initial pool for fit_bands.py."""
from joint import load, write, approx, Q, dyad
from pathlib import Path
import argparse

def T(r):
    return .5/(1-float.fromhex(r["cap"]["s0_hex"]))

def merge(base, files, powers, priority, price=7326.):
    chosen=[r for r in base["caps"] if r["power"] in powers]
    special={1.41,1.43,1.45,1.46,1.47,1.48,1.49,1.50,1.51,1.52,1.529}
    for path in files:
        rows=[r for r in load(path)["caps"] if r["power"] in powers]
        if not rows:continue
        row=rows[0]
        M=price+33000*1.479**-row["power"]*(T(row)>1.479)
        keep=[]
        for i,r in enumerate(rows):
            assert T(r)==T(row) and r["power"]==row["power"]
            good=True
            if 'layer' in r:
                layer=r['layer']
                if i and approx(Q(layer['B'])) not in special:continue
                h=approx(Q(layer['mixed'][0]))
                good=2*M*h>sum(approx(Q(t)) for t in layer['outer'])
            if good:keep.append(r)
        if not keep:
            keep=[dict(row)]
            keep[0].pop('layer',None)
        chosen.extend(dict(t,M=str(dyad(M)),alpha='1/10000000000') for t in keep)
    if priority:
        def key(r):
            return (r["cap"]["s0_hex"],r['power'],str(r['cap']['b']))
        pick={key(r) for path in priority for r in load(path)['caps']}
        chosen=[r for r in chosen if key(r) in pick]
    print('Pool',len(chosen),'records')
    return dict(base,caps=chosen)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('inputs',type=Path,nargs='*')
    p.add_argument('--powers',type=int,nargs='+',default=[15,16])
    p.add_argument('--keep',type=Path,nargs='+',default=[])
    w=p.parse_args()
    write(merge(load(w.base),w.inputs,w.powers,w.keep),w.out)
