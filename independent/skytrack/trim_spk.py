"""Optional archival step. Write small interval subsets of the full SPKs."""
import hashlib
import json
from pathlib import Path
import numpy as np
import spiceypy as sp
from jplephem.spk import SPK

HERE=Path(__file__).resolve().parent
DATA=HERE/'data'
START=2456600.5
STOP=2461450.5
def subset(source,filename):
    target=DATA/filename
    tmp=DATA/(filename+'.tmp')
    if tmp.exists():tmp.unlink()
    a=sp.dafopr(str(source))
    b=sp.spkopn(str(tmp),'Occultation 121716 interval extract',0)
    try:
        sp.dafbfs(a)
        while sp.daffna():
            desc=sp.dafgs(5)
            ident=sp.dafgn()
            sp.spksub(a,desc,ident,(START-2451545)*86400,(STOP-2451545)*86400,b)
    finally:
        sp.dafcls(a);sp.spkcls(b)
    old,new=SPK.open(source),SPK.open(tmp)
    diffs=[]
    t=np.linspace(START+1,STOP-1,17)
    for seg in old.segments:
        a,b=seg.center,seg.target
        diffs.append(np.max(abs(old[a,b].compute(t)-new[a,b].compute(t))))
    old.close();new.close()
    assert max(diffs)<1.e-10
    tmp.replace(target)
    return {'source_name':source.name,'source_SHA256':hashlib.sha256(source.read_bytes()).hexdigest(),
            'output':filename,'TDB_JD_range':[START,STOP],'max_abs_component_change_km':float(max(diffs))}
if __name__=='__main__':
    src=HERE.parent.parent/'raw'/'spk'/'de440s.bsp'
    meta=[subset(src,'de440s_excerpt.bsp'),subset(DATA/'inpop19a.bsp','inpop19a_excerpt.bsp')]
    (DATA/'excerpt_metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
