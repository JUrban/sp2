"""Refit an existing corrected cap with a larger verified root shift."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from weighted_fit import HERE, Q, cap, find_shift, promote


def reweight(n):
    w=json.loads((HERE/f'certificates/d{n}.json').read_text())
    assert len(w['caps'])==1 and w['correction']
    entry=w['caps'][0]
    power=w['powers'][0]
    c=float.fromhex(entry['s0_hex'])
    shift=find_shift(entry,c)
    original=Q(w.get('self_shift','0'))
    with TemporaryDirectory(dir=HERE/'work') as tmp:
        exe=Path(tmp)/'bv3'
        exe.symlink_to(HERE/'bv3')
        while shift>original:
            print(n,'checking shift',shift,flush=True)
            try:
                t,m=cap(entry,n,exe,power,True,shift)
            except AssertionError as e:
                if str(e)!='triangle coefficients':
                    raise
                shift-=Q(1,100)
                continue
            promote(n,[(t,m,power,entry)],tangent='1',shift=shift)
            break


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('dims',nargs='+',type=int)
    for n in p.parse_args().dims:
        reweight(n)
