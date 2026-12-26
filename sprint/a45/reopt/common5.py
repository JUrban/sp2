"""Access the D5 Li certificate and the earlier exact checks."""
from pathlib import Path
import sys
import json

here = Path(__file__).resolve().parent
a44 = here.parent.parent/'a44'/'d5'
sys.path.insert(0,str(a44))
import radial, angular, graph, priced
from radial import Q, marks
