"""Short replay of the three multiplier formulas from the serialized table."""
from replay import HERE, read, verify

if __name__=="__main__":
    rows=read(HERE/'certificates.csv')
    for formula in sorted({r['formula'] for r in rows}):
        row=next(r for r in rows if r['formula']==formula and int(r['dimension'])<=7000)
        print('Formula',formula,flush=True)
        verify([row])
