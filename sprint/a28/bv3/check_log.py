"""Check the archived audit log against the current witness bytes and endpoints.

Run packing.py to independently repeat the proofs. This script only checks provenance.
"""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent


def check_dyadics(witnesses):
    """Ensure binary64 parsing of every hex value gives the same exact rational."""
    from independent import source, hexexact, Q
    count=0
    noncanonical=0
    def walk(x,external):
        nonlocal count,noncanonical
        if isinstance(x,dict):
            for value in x.values():
                walk(value,external)
        elif isinstance(x,list):
            for value in x:
                walk(value,external)
        elif isinstance(x,str) and re.fullmatch(r'-?0x[0-9a-f.]+p[+-]?[0-9]+',x):
            v=float.fromhex(x)
            assert Q(*v.as_integer_ratio())==hexexact(x)
            count+=1
            if x!=v.hex():
                assert external
                noncanonical+=1
    for w in witnesses:
        walk(w,False)
        for cap in w['caps']:
            if 'source' in cap:
                walk(source(w['n'],cap['source']),True)
    print(count,'exactly representable hexadecimal entries, including',
          noncanonical,'noncanonical external entries')


def verify():
    dims=[n for n in range(9,49) if n!=24]
    data=(HERE/'independent.log').read_text()
    rows=re.split(r'(?=^\d+ witness )',data,flags=re.MULTILINE)
    assert rows[0]=='' and len(rows)==len(dims)+1
    author=(HERE/'replay.log').read_text()+(HERE.parents[1]/'a06/bv3/replay.log').read_text()
    endpoints=re.findall(r'^(\d+)D unrestricted density PASS < (\S+)',author,re.MULTILINE)
    assert len(endpoints)==len(dims)
    witnesses=[]
    for n,row in zip(dims,rows[1:]):
        prefix='a09/strong' if n<=12 else 'a19/bv3' if n<=16 else 'a06/bv3'
        raw=(HERE.parents[1]/prefix/'certificates'/f'd{n}.json').read_bytes()
        w=json.loads(raw)
        witnesses.append(w)
        assert dict(endpoints)[str(n)]==w['upper']
        assert w['n']==n and row.startswith(f"{n} witness {sha256(raw).hexdigest()}\n")
        assert row.rstrip().endswith(f" < {w['upper']}\nPASS independent packing checks [{n}]")
        assert row.count("PSD and triples PASS")==len(w['caps'])+len(w.get('weighted',[]))
        assert row.count("cyclic pairs PASS")==len(w.get('shells',w['caps']))+len(w.get('weighted',[]))
        for test in ('angular','rays','radial'):
            assert row.count(f"{n} {test} PASS")==1
    print(len(dims),'matching witness digests and displayed density endpoints')
    print(data.count('PSD and triples PASS'),'base certificates')
    print(data.count('cyclic pairs PASS'),'radial charges')
    print(len(re.findall(r' power [1-9]',data)),'positive powers')
    for regex,label in [(r'couplings PASS (\d+)','coupled shells'),
                        (r'joint angular budget PASS (\d+)','joint charges'),
                        (r'radial PASS (\d+) pieces','finite radial intervals')]:
        print(sum(map(int,re.findall(regex,data))),label)
    print(sum(sum(map(int,x.split(', '))) for x in re.findall(r'angular PASS \[(.*?)\]',data)),
          'angular rectangles')
    if '--inputs' in sys.argv[1:]:
        check_dyadics(witnesses)
    print(max(map(int,re.findall(r'depth (\d+)',data))),'maximum triple subdivision depth')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    verify()
