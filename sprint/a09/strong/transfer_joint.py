"""Use joint angular-BV3 entries obtained in sprint/a02/bv3."""
import json
from pathlib import Path
import sys

def translate(w):
    return {'cap':w['cap'],'power':w['power'],'variance':True,'correction':w.get('corrected',False),
            'joint':{'scale':w['scale'],'cut':w['cut']}}

if __name__=='__main__':
    rows=[translate(json.loads(Path(f).read_text())) for f in sys.argv[2:]]
    Path(sys.argv[1]).write_text(json.dumps(dict(weighted=rows)))
