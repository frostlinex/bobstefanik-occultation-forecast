"""Freeze a minimal self-contained set of ephemerides for the track calculator."""
import csv
import hashlib
import json
import re
from pathlib import Path
import numpy as np
from jplephem.spk import SPK

HERE = Path(__file__).resolve().parent
RAW = HERE.parent.parent/'raw'
DATA = HERE/'data'
OCC = RAW/'occultation'
MAP = RAW/'meta'/'occ121716.html'
BSP = RAW/'spk'/'de440s.bsp'
GM = RAW/'spk'/'gm_de440.tpc'
PARENT = [MAP,BSP,GM,*(OCC/k for k in (
    'star_dr3.csv','star_dr4.csv','star_dr3.json','star_dr4.json',
    'finals2000A.all','horizons_1227.json','function.js','opmap.js'))]

def freeze():
    d = {'upstream_sha256':{str(p.relative_to(RAW)):hashlib.sha256(p.read_bytes()).hexdigest() for p in PARENT}}
    html=MAP.read_text()
    d['map']={k:float(re.search(r'var '+k+r' = ([-0-9.]+);',html)[1]) for k in
              ['x0','y0','xp','yp','RAs','DEs','lon0','lat0','lst','radius1','sigd']}
    d['map']['star']=list(map(float,re.search('target: "([^"]+)"',html)[1].split()))
    d['map']['url']='https://gaiamoons.imcce.fr/occ.php?p=121716'
    for dr in ('dr3','dr4'):
        row=next(csv.DictReader((OCC/f'star_{dr}.csv').open()))
        d[dr]={k:float(v) if k!='source_id' else v for k,v in row.items()}
        d[dr+'_metadata']=json.loads((OCC/f'star_{dr}.json').read_text())
    lines=(OCC/'finals2000A.all').read_text().splitlines()
    d['iers']=[r.rstrip() for r in lines if r[:6] in ['261227','261228']]
    s=json.loads((OCC/'horizons_1227.json').read_text())['result']
    d['jpl_observer']={'origin':'500@399','target':'5549;','solution':'JPL#65','ephemeris':'DE441',
                       'quantities':'1,2,3,20,36,37','table':s.split('$$SOE')[1].split('$$EOE')[0].strip()}
    # Retain only short-window state grids for the calculator.
    # TDB seconds since 2026-12-27 06:30:18 TDB. Cubic Hermite interpolation.
    sp=SPK.open(BSP)
    t=np.arange(-1500.,901.,60.)
    def state(i,j,t):
        x,v=sp[i,j].compute_and_differentiate(2461401.5,(23418.+t)/86400)
        return np.vstack((x,v/86400)).T
    def states(t):
        emb=state(0,3,t)
        return {'earth':emb+state(3,399,t),'moon':emb+state(3,301,t),'sun':state(0,10,t),
                **{str(k):state(0,k,t) for k in [1,2,4,5,6,7,8,9]}}
    series=states(t)
    d['de440s']={'times':t.tolist(),'pv':{k:a.tolist() for k,a in series.items()}}
    d['gm']={k:float(v.replace('D','E')) for k,v in re.findall(r'BODY(\d+)_GM\s*=\s*\(\s*([0-9.+DE\-]+)',GM.read_text()) if k in [*map(str,range(1,11)),'301','399']}
    from scipy.interpolate import CubicHermiteSpline
    tv=t[1:]-22.2
    test=states(tv)
    d['grid_validation_max_position_error_km']={}
    for k,a in series.items():
        v=CubicHermiteSpline(t,a[:,:3],a[:,3:])(tv)
        d['grid_validation_max_position_error_km'][k]=float(np.linalg.norm(v-test[k][:,:3],axis=1).max())
    sp.close()
    (DATA/'context.json').write_text(json.dumps(d,indent=2)+'\n')
if __name__=='__main__': freeze()
