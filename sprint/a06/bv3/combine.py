"""Refit the amplitude and costs across ordinary and weighted BV3 allowances."""
from pathlib import Path
import argparse, sys, json
from fractions import Fraction
from strong_verifier import HERE, cap, compile_checker
from tempfile import TemporaryDirectory
import fit
sys.path.insert(0,str(HERE.parents[1]/'a19/bv3'))
import weighted_fit as wf
wf.HERE=HERE


def run(n,files,extra):
    options=[]
    for path in files:
        witness=json.loads(Path(path).read_bytes())
        if 'caps' in witness:
            assert witness['n']==n and not witness.get('correction')
            powers=witness.get('powers',[0]*len(witness['caps']))
            options.extend(zip(powers,witness['caps']))
        else:
            options.append((0,witness))
    for k,path in extra:
        options.append((int(k),json.loads(Path(path).read_bytes())))
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        if (HERE/'bv3').exists():
            exe.symlink_to(HERE/'bv3')
        else:
            compile_checker(exe)
        rows=[(*cap(w,n,exe,k),k,w) for k,w in options]
    rows.sort(key=lambda r:r[:3])
    w,est,gain=wf.fit(n,[(float(t),float(m),k) for t,m,k,_ in rows])
    rows=[r for r,z in zip(rows,w['costs']) if float(Fraction(z))>1e-8]
    print('expected',est,'gain',gain,'ppm','active',[r[:3] for r in rows],flush=True)
    if rows:
        wf.promote(n,rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('n',type=int)
    p.add_argument('files',nargs='+')
    p.add_argument('--extra',nargs=2,action='append',default=[],metavar=('K','CAPFILE'))
    run(**vars(p.parse_args()))
