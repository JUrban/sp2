"""Replay the average BV3 degree and occupied packing density proofs."""
from pathlib import Path
import sys
import json
import csv
import argparse
from decimal import Decimal
from hashlib import sha256
from tempfile import TemporaryDirectory
import subprocess
from certificate import triple_input,check_pair, Q, arb, ctx

if not __debug__:
    raise RuntimeError('Verification requires Python assertions.')

HERE=Path(__file__).resolve().parent
A09=HERE.parents[1]/'a09'
DIMS=[n for n in range(17,49) if n!=24]
sys.path.insert(0,str(A09))
from replay import angular,radial,ref,counts,validate
from counts import BOUNDS, ROWS, prior

def bases(n):
    rows=[(ref.cap_directory(n,r),r) for r in ROWS[n]['codes']]
    rows.extend((BOUNDS,r) for r in prior(n).get("extra",[]))
    return {r['file']:ref.proof.parameters(r,n,directory)[0] for directory,r in rows}

def canonical(raw):
    w={k:raw[k] for k in ('dim','d_bv','s0_hex','b','a','G')}
    w['format']='bv3_exact_certificate_v1'
    def hx(q):
        return [float.fromhex(x).hex() for x in q]
    w['s0_hex']=float.fromhex(w['s0_hex']).hex()
    w['b']={k:hx(v) for k,v in w['b'].items()}
    w['a']=list(map(hx,w['a']))
    for block in w['G']:
        block['entries']=[list(map(hx,row)) for row in block['entries']]
    return w


def compile_checker(dest):
    src=ref.proof.HERE/'calistra/bv3_c11_verifier.c'
    assert sha256(src.read_bytes()).hexdigest()=='2d2675e1eb171aa4d8501f307c9955c95eca46b11024680e3bbc32d7461e13ea'
    subprocess.run(['cc','-O3','-std=c11','-ffp-contract=off','-fno-fast-math',
                    src,'-lm','-o',dest],check=True)

def cap(w,n,exe,power=0,correction=False,shift=Q(0)):
    scale,a=Q(1),None
    if 'source' in w or 'base' in w:
        scale=Q(w['scale'])
        a=list(map(Q,w['harmonics']))
        w=w['base'] if 'base' in w else canonical(json.loads(bases(n)[w['source']].read_bytes()))
    assert w['dim']==n and type(w['dim']) is int
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/'gram.json'
        path.write_text(triple_input(w))
        result=subprocess.run([exe,'--cert',path],text=True,capture_output=True)
    s=result.stdout
    assert (result.returncode==0 and 'C11_INDEPENDENT_CHECK PASS' in s
            and f' dim={n} ' in s and 'exact_rational_ldlt_pd=PASS' in s
            and '3d_domain_T_le_0=PASS' in s),s+result.stderr
    print(s.splitlines()[1],s.splitlines()[2],sep='\n',flush=True)
    if power:
        assert scale==1 and a is None
        from weighted import weighted_pair
        tau,upper=weighted_pair(w,power,correction,shift)
    else:
        tau,upper=check_pair(w,scale,a)
    return tau,Q((upper*10**6).ceil(),10**6)

def variance(constraints,w):
    """Apply a19's variance improvement only for positive powers."""
    from certificate import dyad,positive,polynomial
    from weighted import augment
    assert type(w['discard_diagonal']) is bool and Q(w['tangent'])==1
    shift=Q(w['self_shift'])
    assert 0<=shift<=1
    result=[]
    for row,h in zip(constraints,w['caps']):
        if row[2]:
            c=dyad(float.fromhex(h['s0_hex']))
            p,N,f=polynomial(h,True,shift)
            boxes=positive(f,Q(-1),c)
            aug=augment([row],[h],shift)[0]
            print('nonnegative diagonal PASS',boxes,'boxes, gamma',float(aug[-1]),flush=True)
            result.append(aug)
        else:
            result.append((*row,Q(0)))
    return result


def verify(n,exe):
    w=json.loads((HERE/f'certificates/d{n}.json').read_text())
    assert w['n']==n and not w.get('extra')
    if 'powers' in w:
        sys.path.insert(0,str(HERE.parents[1]/'a19/bv3'))
        from weighted import radial as check_radial
        assert not w['prior_counts'] and len(w['caps'])==len(w['powers'])
        assert all(type(k) is int and k>=0 for k in w['powers'])
        full=w.get('correction') and not w['discard_diagonal']
        shift=Q(w['self_shift']) if full else Q(0)
        constraints=[(*cap(x,n,exe,k,bool(full),shift),k) for x,k in zip(w['caps'],w['powers'])]
        if w.get('correction'):
            constraints=variance(constraints,w)
    else:
        assert not w.get('correction')
        check_radial=radial
        constraints=[cap(x,n,exe) for x in w['caps']]
    if w['prior_counts']:
        validate([n])
        constraints.extend(counts(n))
    constraints.sort()
    print('degree bounds',[row[:3] for row in constraints],flush=True)
    model=angular(w)
    ctx.prec=768
    den,pairs=check_radial(w,model,constraints)
    old=ref.read(A09/f'certificates/d{n}.json')
    upper=ref.rational(w['upper'])
    assert 0<den<arb(upper) and upper<ref.rational(old['upper'])
    print(f'{n}D unrestricted density PASS < {w["upper"]} ({model[-1]} triangle boxes, {pairs} pair intervals and two rays)',flush=True)

def table(write=False):
    rows=[['n','upper','a09_upper','decrease_ppm','sha256']]
    for n in DIMS:
        raw=(HERE/f'certificates/d{n}.json').read_bytes()
        w=json.loads(raw)
        assert w['n']==n
        new=w['upper']
        old=ref.read(A09/f'certificates/d{n}.json')['upper']
        assert 0<Decimal(new)<Decimal(old)
        ppm=(1-Decimal(new)/Decimal(old))*10**6
        rows.append([str(n),new,old,f'{ppm:.7f}',sha256(raw).hexdigest()])
    path=HERE/'results.csv'
    if write:
        with path.open('w') as stream:
            csv.writer(stream,lineterminator='\n').writerows(rows)
    with path.open() as stream:
        assert list(csv.reader(stream))==rows
    print('PASS',len(DIMS),'matching table entries and SHA-256 digests',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dims',type=int,nargs='*')
    p.add_argument('--write',action='store_true',help='Replace results.csv after full replay')
    args=p.parse_args()
    assert not (args.dims and args.write)
    assert set(args.dims)<=set(DIMS)
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        for n in args.dims or DIMS:
            verify(n,exe)
    if not args.dims:
        table(args.write)
