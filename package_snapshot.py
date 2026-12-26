"""Package the current commit with the replay inputs from the supplied upstream repository."""
from pathlib import Path
import argparse, io, subprocess, tarfile, zipfile
from hashlib import sha256
ROOT=Path(__file__).resolve().parent
EXT='external/alexlegeartis_SpherePackings'
PIN='2c4de7105a1fe291f46628212d1147f56e9aba82'
LI='external/Felpix-Studios_sphere-packing'
LI_PIN='7c17998e895690854512d486e44a824a00c4ee59'
LI_INPUTS=['LICENSE','README.md','preprints/D5-D7/README.md']+[
    f'preprints/D5-D7/data/D{n}/D{n}_BONF_R8_5_2BLK.json' for n in (5,6)]
INPUTS=['CITATION.cff','CITATION.bib','README.md','research/compact_profiles_20261212',
        'research/two_shells_20261225','research/vertex_transfer_20261225',
        'research/contact_layers_20261225','research/nested_counts_37_20261225',
        'research/cohn_listing_20261225','research/cohn_bootstrap_baseline_20261117/SOURCE_MANIFEST.json',
        'verifications/general51_jointp6_20261117']
def git(repo,*args):
    return subprocess.check_output(['git','-C',str(repo),*args])
def pack(path):
    head=git(ROOT,'rev-parse','HEAD').decode().strip()
    hashes={}
    with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as out:
        def add(name,data):
            hashes[name]=sha256(data).hexdigest()
            out.writestr('sphere-packing/'+name,data)
        for directory,prefix,commit,paths in [(ROOT,'',head,[]),(ROOT/EXT,EXT+'/',PIN,INPUTS),
                                             (ROOT/LI,LI+'/',LI_PIN,LI_INPUTS)]:
            data=git(directory,'archive',commit,*paths)
            with tarfile.open(fileobj=io.BytesIO(data),mode='r:') as src:
                for f in src:
                    if f.isdir():continue
                    if not f.isfile():raise RuntimeError('Unsupported Git entry '+f.name)
                    add(prefix+f.name,src.extractfile(f).read())
        add('SNAPSHOT.txt',('Local commit '+head+'\n'+EXT+' is a replay subset at '+PIN+
            '\nSource https://github.com/alexlegeartis/SpherePackings/tree/'+PIN+
            '\n'+LI+' supplies the two matrix inputs at '+LI_PIN+
            '\nSource https://github.com/Felpix-Studios/sphere-packing/tree/'+LI_PIN+
            '\nSee sprint/REPRODUCE.md and REPRODUCE.md for dependencies and external results.\n').encode())
        add('SHA256SUMS',(''.join(f'{h}  {name}\n' for name,h in sorted(hashes.items()))).encode())
    print(path,head,len(hashes),'files')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path)
    pack(p.parse_args().output)
