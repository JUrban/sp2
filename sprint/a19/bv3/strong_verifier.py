"""Replay the average BV3 degree and occupied packing density proofs."""
from pathlib import Path
import sys
import json
from hashlib import sha256
from tempfile import TemporaryDirectory
import subprocess
from certificate import triple_input,Q,arb,ctx
from weighted import weighted_pair

HERE=Path(__file__).resolve().parent
A09=HERE.parents[1]/'a09'
sys.path.insert(0,str(A09))
from replay import angular,radial,ref,counts,validate

def compile_checker(dest):
    src=ref.proof.HERE/'calistra/bv3_c11_verifier.c'
    assert sha256(src.read_bytes()).hexdigest()=='2d2675e1eb171aa4d8501f307c9955c95eca46b11024680e3bbc32d7461e13ea'
    subprocess.run(['cc','-O3','-std=c11','-ffp-contract=off','-fno-fast-math',
                    src,'-lm','-o',dest],check=True)

def cap(w,n,exe,power=0,correction=False,shift=Q(0)):
    assert w['dim']==n and type(w['dim']) is int
    path=Path(exe).with_suffix('.json')
    path.write_text(triple_input(w))
    result=subprocess.run([exe,'--cert',path],text=True,capture_output=True)
    s=result.stdout
    assert (result.returncode==0 and 'C11_INDEPENDENT_CHECK PASS' in s
            and f' dim={n} ' in s and 'exact_rational_ldlt_pd=PASS' in s
            and '3d_domain_T_le_0=PASS' in s),s+result.stderr
    print(s.splitlines()[1],s.splitlines()[2],sep='\n',flush=True)
    tau,upper=weighted_pair(w,power,correction,shift)
    return tau,Q((upper*10**6).ceil(),10**6)

def verify(n,exe):
    w=json.loads((HERE/f'certificates/d{n}.json').read_text())
    assert w['n']==n and not w.get('extra')
    if 'powers' in w:
        from weighted import radial as check_radial
        assert not w['prior_counts'] and len(w['powers']) == len(w['caps'])
        correction=w.get('correction',False)
        assert type(correction) is bool
        shift=Q(w.get('self_shift','0'))
        constraints=[(*cap(x,n,exe,k,correction,shift),k) for x,k in zip(w['caps'],w['powers'])]
        if correction:
            from weighted import augment
            constraints=augment(constraints,w['caps'],shift)
    else:
        check_radial=radial
        constraints=[cap(x,n,exe) for x in w['caps']]
    if w['prior_counts']:
        validate([n])
        constraints.extend(counts(n))
    constraints.sort()
    print('degree bounds',constraints,flush=True)
    model=angular(w)
    ctx.prec=768
    den,pairs=check_radial(w,model,constraints)
    old=ref.read(A09/f'certificates/d{n}.json')
    upper=ref.rational(w['upper'])
    assert 0<den<arb(upper) and upper<ref.rational(old['upper'])
    print(f'{n}D unrestricted density PASS < {w["upper"]} ({model[-1]} triangle boxes, {pairs} pair intervals and two rays)',flush=True)

if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        for n in list(map(int,sys.argv[1:])) or [13,14,15,16]:
            verify(n,exe)
