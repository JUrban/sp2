"""Larger working sets and longer numerical exchange for dimension 47."""
from margins import *
def longer(entry):
    n,c,g,iterations,active=entry
    root=HERE.parent/f'scratch/long{n}_{c}'
    shutil.copytree(HERE.parent/'scratch/discovery',root,symlinks=True,dirs_exist_ok=True)
    src=root/'nested_counts_37_20261225/discovery/example.py'
    s=src.read_text().replace('range(120)',f'range({iterations})').replace('[-310:]',f'[-{active}:]')
    src.write_text(s)
    probes.script=src
    probes.probe((n,c,g))
if __name__=='__main__':
    setup()
    trials=[(47,.50045,.016,315,500),(47,.50067,.022,335,620),(47,.50022,.009,420,310)]
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(longer,trials))
