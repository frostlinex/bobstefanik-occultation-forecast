"""Create a deterministic archive and prove its offline rerun in a fresh folder."""
import hashlib
import json
from pathlib import Path
import re
import sys
import subprocess
import tempfile
import zipfile

H=Path(__file__).resolve().parent
NAME='Bobstefanik_20261227_skytrack'
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    files=sorted([p for p in H.iterdir() if p.suffix in ['.md','.py','.json','.csv','.geojson','.txt']]+
                 [p for p in (H/'data').iterdir() if p.is_file() and p.name!='inpop19a.bsp'])
    manifest=H/'SHA256SUMS'
    manifest.write_text(''.join(f'{digest(p)}  {p.relative_to(H)}\n' for p in files))
    for p in files:
        if p.suffix=='.md':
            for link in re.findall(r'\]\(([^)]+)\)',p.read_text()):
                assert link.startswith('https://') or (H/link).exists(),(p,link)
    bundle=H/(NAME+'.zip')
    with zipfile.ZipFile(bundle,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as z:
        for p in files+[manifest]:
            item=zipfile.ZipInfo(NAME+'/'+str(p.relative_to(H)),date_time=(2026,12,26,5,30,0))
            item.compress_type=zipfile.ZIP_DEFLATED
            z.writestr(item,p.read_bytes())
    with tempfile.TemporaryDirectory(dir=H) as trial:
        target=Path(trial)/NAME
        with zipfile.ZipFile(bundle) as z:
            assert z.testzip() is None
            z.extractall(trial)
        for p in files+[manifest]:assert digest(p)==digest(target/p.relative_to(H))
        out=subprocess.run([sys.executable,'-B','rerun.py'],cwd=target,stdout=subprocess.PIPE,text=True)
        print(out.stdout[-400:])
        out.check_returncode()
        changed=[p.name for p in files if digest(p)!=digest(target/p.relative_to(H))]
        print('Changes after offline reproduction:',changed)
        assert not changed
    (H/(NAME+'.zip.sha256')).write_text(f'{digest(bundle)}  {bundle.name}\n')
    print('Archived',len(files),'files plus manifest in',bundle.name,bundle.stat().st_size,'bytes',digest(bundle))
if __name__=='__main__':main()
