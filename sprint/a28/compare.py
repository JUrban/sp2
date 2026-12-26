"""Exact rational comparisons of the finite printed tables and optional history."""
import csv
from fractions import Fraction
from subprocess import check_output, DEVNULL, CalledProcessError
from check import ROOT, SOURCES, load


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dims = range(97,4097)
    wr, ar, br = map(load,SOURCES)
    w,a,b = [[Fraction(r['upper']) for r in rows] for rows in [wr,ar,br]]
    assert all(0<z<y<x for x,y,z in zip(w,a,b))
    diffs = [int(x['degree'])-int(y['degree']) for x,y in zip(wr,ar)]
    assert diffs.count(0)==3109 and diffs.count(1)==891
    assert all(x['parity']==y['parity']=='0' for x,y in zip(ar,br))
    assert all(x['u']==y['u'] and x['degree']==y['degree'] and y['multiplier']=='1'
               and Fraction(x['D']) < Fraction(y['D']) for x,y in zip(ar[:71],br[:71]))
    assert all(1 < len(y['multiplier'].split()) <= 74 for y in br[71:])
    assert max(len(y['multiplier'].split()) for y in br)==74
    discounts = [10000*(1-y/x) for x,y in zip(w,a)]
    assert min(discounts)//1 == 865 and max(discounts)//1 == 1817
    print("PASS degree and parameter comparisons, improvements in basis points rounded down",
          min(discounts)//1,max(discounts)//1)
    ratios = [z/y for y,z in zip(a,b)]
    for op in [min,max]:
        value = op(ratios)
        print(op.__name__,"a06 / a03 at",ratios.index(value)+97,"exact ratio",value)
    assert ratios[-1] < Fraction(".000116")
    for threshold, start in [('1',97),('.5',557),('.25',833),('.1',1257),('.01',2136),
                             ('.001',3069),('.0005',3498),('.0002',3808),('.0001',4097)]:
        last = max((n for n,ratio in zip(dims,ratios) if ratio >= Fraction(threshold)),default=96)
        assert last+1 == start
    print("PASS all printed ratio thresholds")
    try:
        table = check_output(['git','show','59c8f90:results.csv'],cwd=ROOT,text=True,stderr=DEVNULL)
    except (OSError,CalledProcessError):
        print("Historical comparison skipped because revision is unavailable")
        return
    history = [(int(r['dimension']),Fraction(r['density_strict_upper']))
               for r in csv.DictReader(table.splitlines()) if int(r['dimension']) in dims]
    assert len(history)==len(dims) and set(dict(history))==set(dims)
    hist = dict(history)
    for label,seq,target in [('a03',a,(3878,166,227)),('a06',b,(3880,166,224))]:
        wins = {n for n,x in zip(dims,seq) if x < hist[n]}
        stats = (len(wins),min(wins),max(set(dims)-wins))
        assert stats == target
        print("PASS",label,"vs 59c8f90, wins, first, last miss",*stats)


if __name__ == '__main__':
    main()
