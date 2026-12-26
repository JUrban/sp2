"""All metric signatures with sides in {0,...,7} and triangle perimeter at most 14.
No parity assumption. The fourth class obeys the three additional triangle tests.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'binary'))
from audit import *
def Hn(i):
    return two-Q(i,4) if i else one
def valid(a,b,c):
    if 2*max(a,b,c)>a+b+c or a+b+c>14:return False
    return True
def data():
    table={}
    for a,b,c in product(range(4,8),repeat=3):
        if not valid(a,b,c):
            continue
        labels={(Hn(g),Hn(h),Hn(i),g==0) for g,h,i in product(range(8),repeat=3) if valid(a,g,h) and valid(b,g,i) and valid(c,h,i)}
        table[(Hn(a),Hn(b),Hn(c))]=labels
    return table
if __name__=='__main__':
    sig=data()
    print('ordered negative triples',len(sig),'fourth-label patterns',sum(map(len,sig.values())))
    assert len(sig)==10
    charges(sig)
    multiplicity(sig)
