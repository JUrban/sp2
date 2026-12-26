"""Cross-check the authors' summary tables and independent endpoint identities."""
import csv
from decimal import Decimal
from hashlib import sha256
from density import PRIOR, ROOT, SPRINT, decimal, dimensions, witness

if not __debug__:
    raise RuntimeError("Enable assertions")


def check(n, row):
    rec, digest = witness(n)
    upper = rec['upper' if n<49 else 'density_upper']
    assert row['sha256'] == digest
    assert row['upper' if n<49 else 'density_upper'] == upper
    assert row['bounds_upper' if n<49 else 'previous_upper'] == PRIOR[n]
    assert decimal(upper)<decimal(PRIOR[n])
    gain = (1-Decimal(upper)/Decimal(PRIOR[n]))*10**6
    degree = len(rec['laguerre'])-1
    if n<49:
        assert int(row['split']) == rec['split']
        assert int(row['angular_degree']) == len(rec['long'])-1
        assert int(row['laguerre_degree']) == degree
        assert row['decrease_ppm'] == f'{gain:.7f}'
    else:
        assert row['method'] == ('compact' if decimal(rec['C']) else 'Cohn-Elkies')
        assert int(row['degree']) == degree
        assert row['relative_decrease_ppm'] == f'{gain:.9g}'


def main():
    low, high = SPRINT/'a09', SPRINT/'a18'
    assert sha256((ROOT/'bounds/results.csv').read_bytes()).hexdigest() == (
        '36e3e8a069d061999728e787df2b24e3b95ebcc11e581cfd369ec451eee7e257')
    assert sha256((high/'baseline.csv').read_bytes()).hexdigest() == (
        '71cf111e14689e1de29b492363aeb6ea5c809191edc115db681b7fe40e32b9c2')
    dims = [n for n in range(9,280) if n!=24]
    assert dimensions() == dims
    for folder,key,expect in [(low,'n',dims[:39]),(high,'dimension',dims[39:])]:
        with (folder/'results.csv').open() as f:
            table = list(csv.DictReader(f))
        assert [int(r[key]) for r in table]==expect
        for n,row in zip(expect,table):
            check(n,row)
        print(f"{folder.name} matched {len(table)} table rows")


if __name__ == '__main__':
    main()
