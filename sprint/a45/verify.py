"""Check the supplementary D6 inequalities and density computation."""
from common import *
import pairs,tangent

def density(delta):
    V=arb.pi()**3/6
    base=V*R2**3-M[16,16]/2
    print('base',base,'crop',base+delta)
    print('finite',V/(base+delta),'with a19',V/(base+delta)*(1-Q(8,10**5)))
if __name__=='__main__':
    check_data()
    pairs.all_pairs()
    tangent.check()
    density(Q(366,10**6))
