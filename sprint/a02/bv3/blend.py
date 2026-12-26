"""Form a trial convex combination of two BV3 block witnesses."""
from jfit import *
from export import encode
from certificate import dyad
import copy

def blend(r,w,delta):
    assert r['dim']==w['dim'] and r['d_bv']>=w['d_bv']
    assert float.fromhex(r['s0_hex'])<=float.fromhex(w['s0_hex'])
    t=dyad(delta)
    b=copy.deepcopy(r)
    def mix(x,y=Q(0)):return encode(number(x)*(1-t)+y*t)
    b['a']=[mix(x,number(w['a'][i]) if i<len(w['a']) else Q(0)) for i,x in enumerate(r['a'])]
    b['b']={k:mix(x,number(w['b'][k])+(dyad(1e-20) if k=='b00' else Q(0))) for k,x in r['b'].items()}
    for k,g in enumerate(b['G']):
        other=w['G'][k]['entries'] if k<len(w['G']) else []
        for i,row in enumerate(g['entries']):
            for j,q in enumerate(row):
                row[j]=mix(q,number(other[i][j]) if max(i,j)<len(other) else Q(0))
    return b

def tryit(seed,scale,k,secondary,margin,corrected=False):
    w=json.loads(Path(seed).read_text());m=Shrink(w);n=m.n
    old=ref.read(A09/f'certificates/d{n}.json')
    X,Y,cc=kernel(old); cut=dyad(.5*(1-float(X[-1]))-1e-5)
    b=json.loads(Path(secondary).read_text())
    b=b.get("cap",b.get("caps",[b])[0])
    z,_=solve(m,old,scale,power=k,corrected=corrected)
    r=candidate(m,m.c,z,margin*.3*z[0]/3)
    print('N1',approx(polynomial(r)[1]),'N2',approx(polynomial(b)[1]),flush=True)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        if (HERE/"bv3").exists(): exe.symlink_to(HERE/"bv3")
        else: compile_checker(exe)
        for delta in [0,.001,.005,.02,.08,.2,.4]:
            q=blend(r,b,delta)
            try:
                row=cap_joint(q,n,exe,k,dyad(scale),cut,cc,corrected)
            except AssertionError as e:
                print('rejected',delta,str(e)[-200:],flush=True)
                continue
            print('PASS objective',delta,approx(row[1]),flush=True)
            Path(seed+'.blend.json').write_text(json.dumps(q))
            return q,row,cut,dyad(scale)
if __name__=="__main__":
    path,scale,k,second,margin=sys.argv[1:6]
    corrected="--corrected" in sys.argv[6:]
    trial=tryit(path,float(scale),int(k),second,float(margin),corrected)
    if trial:
        q,row,cut,sc=trial
        save(q,row,cut,sc,corrected)
