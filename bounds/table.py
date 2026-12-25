"""Rebuild the comparison table for the checked JSON witnesses."""
import csv
from decimal import Decimal as D
from fractions import Fraction
from hashlib import sha256
from inputs import HERE, ROWS, ref

def write():
    with (HERE/"results.csv").open("w") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(["n","upper","previous_upper","relative_decrease_ppm","degree","amplitude","sha256"])
        for n,row in ROWS.items():
            path=HERE/f"certificates/d{n}.json"
            certificate=ref.read(path)
            prev=D(row["upper"])
            current=D(certificate["upper"])
            assert 0<current<prev
            gain=(1-current/prev)*10**6
            writer.writerow([n,current,prev,f"{gain:.7f}",len(certificate["laguerre"])-1,
                             float(Fraction(certificate["amplitude"])),sha256(path.read_bytes()).hexdigest()])
if __name__=="__main__":
    write()
