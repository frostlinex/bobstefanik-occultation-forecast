"""Refresh independent astrometric checks. Never invoked by calculation."""
from pathlib import Path
import datetime as dt, json,time,requests,urllib.parse
HERE = Path(__file__).resolve().parent
DATA=HERE/'data'
TAP='https://gea.esac.esa.int/tap-server/tap/'
JPL='https://ssd.jpl.nasa.gov/api/horizons.api'
def save(name, response, url, params):
    out=DATA/name
    out.write_bytes(response.content)
    out.with_suffix('.request.json').write_text(json.dumps({'utc':dt.datetime.now(dt.timezone.utc).isoformat(),'url':url,'params':params,'response_url':response.url}, indent=2)+'\n')
def adql(name, query):
    url=TAP+'async'
    params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':query,'PHASE':'RUN'}
    s=requests.Session()
    r=s.post(url,data=params,allow_redirects=False,timeout=30)
    r.raise_for_status()
    if 'Location' not in r.headers: raise ValueError(r.text[:1000])
    u=urllib.parse.urljoin(url,r.headers['Location'])
    for k in range(60):
        r=s.get(u+'/phase',timeout=30)
        if r.text.strip() in ['COMPLETED','ERROR','ABORTED']: break
        time.sleep(1)
    if r.text.strip()!='COMPLETED': raise ValueError(s.get(u+'/error',timeout=15).text[:1000])
    r=s.get(u+'/results/result',timeout=60)
    r.raise_for_status()
    save(name,r,url,params)
def horizons(name,kw):
    params=dict(format='json',OBJ_DATA='NO',MAKE_EPHEM='YES',CSV_FORMAT='YES',**kw)
    r=requests.get(JPL,params=params,timeout=60)
    r.raise_for_status()
    if '$$SOE' not in r.json()['result']: raise ValueError(r.text[:500])
    stripped_horizons(name,r.json()['result'],r.url,params,dt.datetime.now(dt.timezone.utc).isoformat())
def stripped_horizons(name, s, url, params, utc):
    # Preserve ephemeris rows and target provenance only.
    hdr=s.split("Initial IAU76")[0].split("$$SOE")[0]
    table=s.split('$$SOE')[1].split('$$EOE')[0]
    (DATA/name).write_text(json.dumps({'result':hdr+'$$SOE'+table+'$$EOE'},indent=2)+'\n')
    (DATA/name).with_suffix('.request.json').write_text(json.dumps({'utc':utc,'url':JPL,'params':params,'response_url':url,'stored':'target header up to Initial IAU76 or start of data, and ephemeris rows'},indent=2)+'\n')
def orbit():
    adql('orbit.csv','SELECT source_id,number_mp,denomination,n_observations,n_observations_fit,arc_length,epoch_state_vector,h_state_vector,h_state_vector_var_covar_matrix FROM gaiadr4.sso_source WHERE number_mp IN (1,2,3,4,6,7,10,15,16,29,31,52,65,87,88,107,324,451,511,532,624,704,5549) AND "type"=3 ORDER BY number_mp')
INPOP='https://ftp.imcce.fr/pub/ephem/planets/inpop19a/'
def inpop_header():
    for k in ('TDB','TCB'):
        name=f'inpop19a_{k}_m100_p100.header'
        r=requests.get(INPOP+name,timeout=30);r.raise_for_status()
        save(name,r,INPOP+name,{})
def vectors():
    vec=dict(COMMAND="'5549;'",EPHEM_TYPE="'VECTORS'",REF_PLANE="'FRAME'",OUT_UNITS="'KM-S'",VEC_TABLE="'2'",VEC_CORR="'NONE'")
    horizons("jpl_ssb.json",dict(vec,CENTER="'500@0'",START_TIME="'2026-12-27 06:00'",STOP_TIME="'2026-12-27 06:24'",STEP_SIZE="'1m'"))
    horizons("jpl_helio.json",dict(vec,CENTER="'500@10'",START_TIME="'2014-01-01'",STOP_TIME="'2027-01-01'",STEP_SIZE="'60d'"))
def inpop_spk():
    import tarfile,io,hashlib
    url=INPOP+'inpop19a_TDB_m100_p100_spice.tar.gz'
    r=requests.get(url,timeout=120);r.raise_for_status()
    with tarfile.open(mode='r:gz',fileobj=io.BytesIO(r.content)) as t:
        print(t.getnames()[:30])
        entry=next(m for m in t.getmembers() if m.isfile() and m.name.endswith('.bsp'))
        (DATA/'inpop19a.bsp').write_bytes(t.extractfile(entry).read())
    (DATA/'inpop19a.request.json').write_text(json.dumps({'url':url,'utc':dt.datetime.now(dt.timezone.utc).isoformat(),'archive_SHA256':hashlib.sha256(r.content).hexdigest(),'member':entry.name},indent=2)+'\n')
def local_stars():
    # Differential comparison within 6 degrees. Join only stable source IDs.
    adql('field.csv',"""SELECT a.source_id,a.ra,a.dec,a.parallax,a.pmra,a.pmdec,
    b.ra AS ra4,b.dec AS dec4,b.parallax AS parallax4,b.pmra AS pmra4,b.pmdec AS pmdec4,
    b.phot_g_mean_mag AS gstar,b.bp_rp AS colour
    FROM gaiadr3.gaia_source AS a JOIN gaiadr4.gaia_source AS b ON a.source_id=b.source_id
    WHERE 1=CONTAINS(POINT('ICRS',a.ra,a.dec),CIRCLE('ICRS',184.156655,5.701786,6.0))
    AND a.ruwe<1.2 AND b.ruwe<1.2 AND a.phot_g_mean_mag BETWEEN 9.5 AND 12
    AND abs(a.phot_g_mean_mag-b.phot_g_mean_mag)<0.1 AND a.parallax>0 AND b.parallax>0""")
def star_flags():
    adql('flags.csv',"""SELECT source_id,ruwe,astrometric_gof_al,astrometric_excess_noise,astrometric_matched_transits,visibility_periods_used,astrometric_sigma5d_max,rv_used_in_astrometry
    FROM gaiadr4.gaia_source WHERE source_id=3894474175608117376""")
def topocentric():
    from geometry import Scene,geod,utc
    for t in (-280,-150,-120,-90,0,230):
        lon,lat,h=geod(Scene(t).center())
        kwargs=dict(COMMAND="'5549;'",EPHEM_TYPE="'OBSERVER'",CENTER="'coord@399'",COORD_TYPE="'GEODETIC'",
                    SITE_COORD=f"'{lon:.9f},{lat:.9f},0.0'",START_TIME="'"+utc(t-1)[:19].replace('T',' ')+"'",
                    STOP_TIME="'"+utc(t+1)[:19].replace('T',' ')+"'",STEP_SIZE="'2'",
                    QUANTITIES="'1,2,20'",TIME_DIGITS="'FRACSEC'",ANG_FORMAT="'DEG'",EXTRA_PREC="'YES'")
        horizons(f'topo_{t:+d}.json',kwargs)
        print(t,kwargs['SITE_COORD'],flush=True)
def astr5():
    adql('astraea.csv','SELECT source_id,number_mp,denomination,n_observations,n_observations_fit,arc_length,epoch_state_vector,h_state_vector,h_state_vector_var_covar_matrix FROM gaiadr4.sso_source WHERE number_mp=5 AND "type"=3')
def sso_astrometry():
    adql('sso_astrometry.csv',"""SELECT transit_id,observation_id,epoch,ra,dec,ra_error_random,dec_error_random,ra_dec_correlation_random,ra_error_systematic,dec_error_systematic,ra_dec_correlation_systematic,x_gaia,y_gaia,z_gaia,x_gaia_geocentric,y_gaia_geocentric,z_gaia_geocentric,position_angle_scan FROM gaiadr4.sso_observation WHERE source_id=-4284911806 ORDER BY epoch""")

def nss_flags():
    adql('nss.csv','SELECT source_id,non_single_star FROM gaiadr4.all_source_flags WHERE source_id=3894474175608117376')

if __name__=='__main__':
    import argparse
    options={'orbit':orbit,'astraea':astr5,'sso':sso_astrometry,'vectors':vectors,
             'topocentric':topocentric,'flags':star_flags,'nss':nss_flags,
             'field':local_stars,'header':inpop_header,'inpop':inpop_spk}
    cli=argparse.ArgumentParser(description='Optional network refresh. Replaces selected data in this copy.')
    cli.add_argument('queries',nargs='+',choices=options)
    for which in cli.parse_args().queries: options[which]()
