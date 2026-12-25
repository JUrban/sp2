"""Exploratory transport with larger margins for the two hardest dimensions."""
from probes import HERE,ProcessPoolExecutor
from extend_seeds import probes,setup
import shutil,json
def attempt(entry):
    n,c,g,m,t=entry
    root=HERE.parent/f'scratch/margins{n}_{c}'
    shutil.copytree(HERE.parent/'scratch/discovery',root,symlinks=True,dirs_exist_ok=True)
    (root/'contact_layers_20261225/seeds.json').write_text(json.dumps(list(probes.seeds.values())))
    src=root/'nested_counts_37_20261225/discovery/example.py'
    s=src.read_text().replace('2e-7 if batch',f'{m} if batch').replace('width = tmargin + prec',f'width = {t} * tmargin + prec')
    src.write_text(s)
    probes.script=src
    probes.probe((n,c,g))
if __name__=='__main__':
    setup()
    trials=[(36,.50052,.017,1.3e-6,1),(47,.50032,.017,3e-7,4),
            (36,.50034,.011,4e-7,1.4),(47,.5006,.021,2e-7,2)]
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(attempt,trials))
