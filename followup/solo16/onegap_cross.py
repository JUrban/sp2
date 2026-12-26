"""Second implementation of the arithmetic in onegap.pdf. Requires SymPy."""
from ast import Assign,Name,literal_eval,parse
from pathlib import Path
import even_cross,contact_cross,parity_cross

def check():
    tree=parse(Path(__file__).with_name('onegap_check.py').read_text())
    def extract(key):
        value,=[literal_eval(z.value) for z in tree.body if isinstance(z,Assign)
                and isinstance(z.targets[0],Name) and z.targets[0].id==key]
        return value
    parity_cross.audit()
    contact_cross.audit(dict(s=4,tail=6,z=extract('contacts')))
    even_cross.audit(dict(s=3,z=extract('even')))

if __name__=='__main__':check()
