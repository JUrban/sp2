"""Remove numerically inactive charges, then verify every retained term."""
from strong_verifier import *
import copy

def prune(source,threshold=Q(1,10**10)):
    w=copy.deepcopy(source)
    slots=w['shells']
    keep={i for i,v in enumerate(w['costs']) if Q(v)>=threshold}
    for i in reversed(range(len(slots))):
        if i in keep and 'inner' in slots[i]:
            keep.add(slots[i]['inner'])
    short=[i for i in range(len(slots)) if i in keep]
    bases=sorted({slots[i]['base'] for i in short})
    w['caps']=[w['caps'][i] for i in bases]
    for i in short:
        slots[i]['base']=bases.index(slots[i]['base'])
        if 'inner' in slots[i]:
            slots[i]['inner']=short.index(slots[i]['inner'])
    w['shells']=[slots[i] for i in short]
    w['weighted']=[z for i,z in enumerate(w['weighted'],len(slots)) if i in keep]
    w['costs']=[v for i,v in enumerate(w['costs']) if i in keep]
    return w

if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        for n in map(int,sys.argv[1:]):
            path=HERE/f'certificates/d{n}.json'
            raw=path.read_bytes()
            source=json.loads(raw)
            for exponent in [10,11,12,13,14,15]:
                w=prune(source,Q(1,10**exponent))
                if w==source: break
                try:
                    verify_data(n,exe,w)
                except AssertionError:
                    print('retry at smaller threshold',flush=True)
                    continue
                assert raw==path.read_bytes()
                path.write_text(json.dumps(w,separators=(',',':'))+'\n')
                print(n,'saved',len(w['shells']),len(w['weighted']),flush=True)
                break
