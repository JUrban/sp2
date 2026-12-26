"""Recompute the D6 count comparisons using exact rational witness data."""
import sys
from pathlib import Path
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
import audit, counts, joint, lift
from core import A, X, Q, M, R2, arb, comb, json, loss, witness, z

def tangents():
    raw = json.loads((witness/'small.json').read_text())
    values = []
    for k,row in enumerate(raw):
        *v,r = [Q(t,10**14) for t in row]
        cc = [v[i:i+16] for i in range(0,len(v),16)]
        val = loss-counts.cost(A[0],(z-M([cc[0]])).entries())/2
        val -= sum((counts.cost(m,w) for m,w in zip(A[1:],cc[1:])),Q(0))/2
        val += r*(1 if k<6 else k+72)
        values.append((val*10**6,r*10**6))
    assert len(values)==9 and values[6][1]<0<values[8][1]
    return values

def basic_angular(n):
    raw = json.loads((witness/'angular.json').read_text())
    scale = raw['scale']
    h = Q(sum(sum(row) for row in raw['F'][0]),6*scale)+Q(sum(raw['g']),2*scale)
    r = Q(raw['r'],scale)
    assert 3<=n<=79
    return comb(n,2)*(r-Q(2,10000))-n*h-comb(n,3)*Q(4,10000)

def standard_joint():
    W,a,h,r = joint.read(witness/'joint11.json')
    return comb(79,2)*r-79*h-comb(79,3)*Q(18,100000)

def graphs():
    # The sharper rows in lift.py with the same charge and cap constants.
    cs = [[5065543,21277864,41101258,49702400,36553490,17124320,0,0,0,3038072],
          [7718170,23188716,26000600,13817455],
          [10372184,25132524,21082246,6330308]]
    return dict(zip((77,78,79), lift.revised(Q(146,1000),cs,lift.v_star,lift.h_star,Q(232,10000))))

def assemble(ang=None):
    rows = tangents()
    low = [v for v,r in rows[:3]]
    high = [v for v,r in rows[3:6]]
    graphs79 = graphs()
    usual = standard_joint()
    def raw(n,m):
        c,r = rows[6]
        return c+(n-78)*r-1200*m
    def pairs(n):
        return comb(n,2)*Q(9,1000)
    def angular(n):
        return pairs(n)+basic_angular(n)+graphs79.get(n,0)
    def upgraded(n):
        return pairs(n)+graphs79[n]+ang[n]
    # Every entry is a lower bound over the indicated whole range.
    cases = {
        'm>=6': min(high),
        '3<=m<=5 n<=57': raw(57,5),
        '3<=m<=5 n>=58': min(high)-270+angular(58),
        'm<=2 n<=74': raw(74,2),
        'm=2 n>=75': min((x+y)/2 for x,y in zip(low,high))-90+angular(75),
        'm<=1 n=75,76': raw(76,1)+angular(75),
        'm<=1 n=77': raw(77,1)+(angular(77) if ang is None else upgraded(77)),
        'm=1 n=78 first middle segment': low[0]+angular(78),
        'm=1 n=78 later middle segments': min(low[1:])+(angular(78) if ang is None else upgraded(78)),
        'm=0 n=78': raw(78,0)+(angular(78) if ang is None else upgraded(78)),
        'm=1 n>=79': min(low)+usual+pairs(79)+graphs79[79],
        'm=0 n>=80': rows[8][0]+usual+pairs(79)+graphs79[79],
        'm=0 n=79': rows[7][0]+pairs(79)+graphs79[79]+(usual if ang is None else ang[79]),
    }
    for k,v in cases.items():
        print(k,float(v))
    key = min(cases,key=cases.get)
    print('minimum',key,float(cases[key]),flush=True)
    return cases[key]

def endpoint(gain,alone,combined):
    V = arb.pi()**3/6
    C = R2**3*V-loss+gain/10**6
    assert V/C<arb(Q(alone,10**15))
    assert V/C*Q(12499,12500)<arb(Q(combined,10**15))
    print('crop',C)
    print('alone',V/C)
    print('with exterior',V/C*Q(12499,12500),flush=True)

def baseline():
    g = Q(361382284,10**5)
    assert assemble()>g
    endpoint(g,400228501740670,400196483460530)

if __name__=='__main__':
    audit.audit()
    baseline()
