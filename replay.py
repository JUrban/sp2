"""Run the proof checks in REPRODUCE.md. External theorems remain separate inputs."""
import argparse
from hashlib import sha256
from pathlib import Path
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
SCOPES=('weighted','geometry','constructions','flags','cyclic')
ENV=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')

def run(script,*args,log=None):
    cmd=[sys.executable,str(script),*args]
    print('Running',*cmd[1:],flush=True)
    proc=subprocess.run(cmd,cwd=ROOT,env=ENV,stdout=subprocess.PIPE,text=True)
    if proc.returncode:
        print(proc.stdout[-3000:],file=sys.stderr)
        proc.check_returncode()
    if log is not None:
        previous=(ROOT/log).read_text().splitlines()
        if sorted(proc.stdout.splitlines())!=sorted(previous):
            raise ValueError(f'{script} passed but its output differs from {log}')
    print(' ',proc.stdout.strip().splitlines()[-1],flush=True)

def checksums():
    manifest=ROOT/'SHA256SUMS'
    if manifest.exists():
        paths=set()
        for line in manifest.read_text().splitlines():
            digest,name=line.split('  ',1)
            path=(ROOT/name).resolve()
            if not path.is_relative_to(ROOT) or path in paths:
                raise ValueError(name)
            if sha256(path.read_bytes()).hexdigest()!=digest:
                raise ValueError('Archive differs at '+name)
            paths.add(path)
        print('Checked',len(paths),'files against SHA256SUMS',flush=True)

def main():
    if not __debug__:sys.exit('Enable assertions')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scope',choices=SCOPES,action='append',
                        help='Repeat for multiple groups. Default is every group.')
    parser.add_argument('--jobs',type=int,default=4,help='Workers for the cyclic checks')
    args=parser.parse_args()
    if args.jobs<1:parser.error('Expected a positive job count')
    scopes=args.scope or SCOPES
    checksums()
    if 'weighted' in scopes:
        run('weighted/verify.py',log='weighted/replay.log')
        run('weighted/tail.py',log='weighted/tail.log')
    if 'geometry' in scopes:
        for name in ('cells','second_shell','defect','boundary','local_rank','incomplete','planar9'):
            run(f'geometry/check_{name}.py')
        for name in ('planar10','line13'):
            run(f'geometry/{name}/check.py')
    if 'constructions' in scopes:
        for name in ('kummer26','vardy27'):
            for script in sorted((ROOT/'constructions'/name).glob('verify*.py')):
                run(script.relative_to(ROOT))
    if 'flags' in scopes:
        run('flags/current.py',log='flags/current.log')
    if 'cyclic' in scopes:
        for name in ('bounds','high','beyond','far'):
            file='certify.py' if name=='far' else 'verify.py'
            run(f'{name}/{file}','--jobs',str(args.jobs),log=f'{name}/replay.log')
    if set(scopes)==set(SCOPES):
        original=(ROOT/'results.csv').read_bytes()
        run('summarize.py')
        if original!=(ROOT/'results.csv').read_bytes():
            raise ValueError('Recomputed results.csv differs from the original')
    print('PASS for',', '.join(scopes))

if __name__=='__main__':main()
