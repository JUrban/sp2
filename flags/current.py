"""Current endpoints, including two-face feedback in dimensions five and six."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import check as initial
from feedback import check,rat
from seven import solve

claims=dict(initial.claims)
for n,upper in [(5,'0.504437297706625'),(6,'0.400339769586546'),(7,'0.316363789524426')]:
    claims[n]=(upper,initial.claims[n][1])
if __name__=='__main__':
    if not __debug__: sys.exit('Enable assertions')
    for n,(upper,old) in claims.items():
        new=solve() if n==7 else check(n)
        assert 0<new<rat(upper)<rat(old)
        print(f'{n}D PASS < {upper} < {old}')
