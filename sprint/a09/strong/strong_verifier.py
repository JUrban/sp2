"""Replay the average BV3 degree and occupied packing density proofs."""
from pathlib import Path
import sys
import json
from hashlib import sha256
from tempfile import TemporaryDirectory
import subprocess
from certificate import adjustment,coupled_pair,coupled_weights,family_polynomial,cyclic,family,from_family,triple_input,check_pair, Q, arb, ctx

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from replay import kernel,angular,radial,ref,counts,validate

def compile_checker(dest):
    src=ref.proof.HERE/'calistra/bv3_c11_verifier.c'
    assert sha256(src.read_bytes()).hexdigest()=='2d2675e1eb171aa4d8501f307c9955c95eca46b11024680e3bbc32d7461e13ea'
    subprocess.run(['cc','-O3','-std=c11','-ffp-contract=off','-fno-fast-math',
                    src,'-lm','-o',dest],check=True)

def triple(w,n,exe):
    assert w['dim']==n and type(w['dim']) is int
    path=Path(exe).with_suffix('.json')
    path.write_text(triple_input(w))
    result=subprocess.run([exe,'--cert',path],text=True,capture_output=True)
    s=result.stdout
    assert (result.returncode==0 and 'C11_INDEPENDENT_CHECK PASS' in s
            and f' dim={n} ' in s and 'exact_rational_ldlt_pd=PASS' in s
            and '3d_domain_T_le_0=PASS' in s),s+result.stderr
    print(s.splitlines()[1],s.splitlines()[2],sep='\n',flush=True)

def round_up(tau,upper):
    return tau,Q((upper*10**6).ceil(),10**6)

def cap(w,n,exe):
    triple(w,n,exe)
    return round_up(*check_pair(w))

def compact(caps,shells,n,exe,alpha=None):
    assert len(caps)>0 and len(shells)>0
    for w in caps: triple(w,n,exe)
    polys=[family(w) for w in caps]
    ans=[]
    for shell in shells:
        k=shell["base"]
        assert type(k) is int and 0<=k<len(caps)
        c,p,N=family_polynomial(caps[k],polys[k],shell)
        T,count=round_up(*cyclic(n,c,p,N))
        assert not ans or T>ans[-1][0]
        a=Q(0)
        if 'inner' in shell:
            j=shell['inner']
            assert alpha is not None and type(j) is int and 0<=j<len(ans)
            L,B=ans[j]
            coeff=list(map(Q,shell['q']))
            boxes=coupled_pair(n,p,T,L,coeff)
            count,a=adjustment(count,B,coeff)
            print('inner correction PASS',j,'boxes',boxes,flush=True)
        ans.append((T,count))
        if alpha is not None: alpha.append(a)
    return ans

def verify(n,exe):
    w=json.loads((HERE/f'certificates/d{n}.json').read_text())
    assert w['n']==n and not w.get('extra')
    if 'shells' in w:
        alpha=[]
        constraints=compact(w['caps'],w['shells'],n,exe,alpha)
        assert not w['prior_counts']
        coupled_weights(w['costs'][:len(alpha)],w['shells'],constraints,alpha)
    else:
        constraints=[cap(x,n,exe) for x in w['caps']]
    if w['prior_counts']:
        validate([n])
        constraints.extend(counts(n))
    constraints.sort()
    print('effective denominators',constraints,flush=True)
    model=angular(w)
    ctx.prec=768
    if 'weighted' in w:
        import power
        extra=power.weighted_caps(w['weighted'],n,exe,kernel(w)[-1])
        ctx.prec=768
        den,pairs=power.radial(w,model,[(t,m,0,Q(0)) for t,m in constraints]+extra)
    else:
        den,pairs=radial(w,model,constraints)
    old=ref.read(HERE.parent/f'certificates/d{n}.json')
    upper=ref.rational(w['upper'])
    assert 0<den<arb(upper) and upper<ref.rational(old['upper'])
    print(f'{n}D unrestricted density PASS < {w["upper"]} ({model[-1]} triangle boxes, {pairs} pair intervals and two rays)',flush=True)

if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/'bv3'
        compile_checker(exe)
        for n in list(map(int,sys.argv[1:])) or [9,10,11,12]:
            verify(n,exe)
