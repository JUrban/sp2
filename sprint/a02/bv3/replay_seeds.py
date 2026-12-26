"""Replay the complete degree-12 power fits in seeds/*_f.json."""
from variance import HERE
from strong_verifier import compile_checker,cap,angular,ref,arb,ctx
from weighted import radial
from tempfile import TemporaryDirectory
from pathlib import Path
import json

if __name__=="__main__":
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        for path in sorted((HERE/'seeds').glob('*_f.json')):
            w=json.loads(path.read_text())
            n=w['n']
            assert not w.get('extra') and not w['prior_counts']
            assert len(w['caps'])==len(w['powers'])==1 and not w.get("correction")
            k=w['powers'][0]
            guards=[(*cap(w['caps'][0],n,exe,k),k)]
            model=angular(w)
            ctx.prec=768
            den,pairs=radial(w,model,guards)
            assert 0<den<arb(ref.rational(w['upper']))
            print(path.name,'density PASS <',w['upper'],pairs,'pair intervals',flush=True)
