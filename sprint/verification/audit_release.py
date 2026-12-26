"""Cross-check the delivered ZIP and companion CSVs. Pass their common directory."""
from pathlib import Path
import sys
if not __debug__:
    raise RuntimeError("Enable assertions")
from decimal import Decimal as D
from fractions import Fraction as F
import csv, io, re, hashlib, zipfile
from flint import arb as A,ctx
ctx.prec=186
path=Path(sys.argv[1])
with zipfile.ZipFile(path/"sphere-packing.zip") as z:
 def read(p):return z.read("sphere-packing/"+p)
 base=read('results.csv')
 assert hashlib.sha256(base).hexdigest()=='3f45362463b81b45de6c32da9ff9c04d8f49b97b21d651d6ed8a97b161afbd54'
 old={int(r['dimension']):F(r['density_strict_upper']) for r in csv.DictReader(io.StringIO(base.decode()))}
 assert set(old)==set(range(5,4097))-{8,24}
 data=list(csv.DictReader((path/"results.csv").open()))
 assert [int(r['dimension']) for r in data]==sorted(set(range(5,65537))-{8,24})
 assert read('sprint/results.csv')==(path/'results.csv').read_bytes()
 best={int(r['dimension']):r['density_strict_upper'] for r in data}
 gains={}
 for r in data:
  n=int(r['dimension'])
  assert 0<D(r['density_strict_upper'])<1
  if n in old:
   assert F(r['baseline_59c8f90'])==old[n]
   current=F(best[n])
   factor=F(r['improvement_factor_floor'])
   assert 1<factor<=old[n]/current
   gains[n]=old[n]/current
  else:assert not r['baseline_59c8f90'] and not r['improvement_factor_floor']
 print('PASS all individual rows and exact rational factors for',len(gains),'comparisons')
 print('Largest and smallest factor dimensions',max(gains,key=gains.get), min(gains,key=gains.get))
 report=read('sprint/REPORT.md').decode()
 lines=[s.split('|')[1:-1] for s in report.split('## Defects')[0].splitlines() if re.match(r'\| \d',s)]
 assert len(lines)==22
 for row in lines:
  n,s,g,*hist=[v.strip().replace(',','') for v in row]
  n=int(n)
  if hist:
   assert old[n]==F(hist[0]) and best[n]==s and F(g)<=gains[n]<F(g)+F(1,10**6),(n,s,g)
  else:
   man,exp=re.fullmatch(r'\$([\d.]+)\\cdot10\^\{(-\d+)\}\$',s).groups()
   assert D(man).scaleb(int(exp))>=D(best[n]),(n,s,best[n])
   if g!='—':assert F(g)<=gains[n],(n,g)
 print('PASS',len(lines),'report sample rows with directed rounding')
 idx=set(z.namelist())
 sources={v['proof'] for v in data}
 sources|={w for v in data for w in v['witness'].split(" + ")}
 assert all('sphere-packing/sprint/'+s in idx for s in sources)
 print('PASS all',len(sources),'distinct proof and witness paths')
 assert read('sprint/lead/continuation/coefficients.csv')==(path/'coefficients.csv').read_bytes()
 coeff=list(csv.DictReader((path/'coefficients.csv').open()))
 nxt=65537
 for row in coeff:
  l,r=map(int,(row['start'],row['stop_inclusive']))
  assert nxt==l<=r
  nxt=r+1
  c=A(row['upper_coefficient'])
  p=A(l).log()/A(l).root(3)
  assert c<A('2.837') and c+p/8<A('2.8596') and c+p/3<A('2.8991')
 assert nxt==10**8
 print('PASS three coefficients on',len(coeff),'intervals covering',nxt-65537,'additional dimensions')
 assert read('sprint/verification/checks.csv')==(path/'checks.csv').read_bytes()
 runs=list(csv.DictReader((path/'checks.csv').open()))
 assert len(runs)==len(set(r['group'] for r in runs))==39
 assert all(r['status']=='PASS' for r in runs)
 print('PASS all checks recorded')
for d in range(5,14):
 total=0
 for h in range(d+1):
  for j in range(d-h+1):
   for q in range((5*(d-h)-3*j)//2+1):
    r=10*d-6*h-3*j-q
    assert 4*h+2*j+q+r//3<=6*d-4
    if d>=12:assert 4*h+2*j+q+20<=6*d-4
    total+=1
 print('PASS rank count',d,total)
