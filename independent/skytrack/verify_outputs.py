"""Tests after a complete offline regeneration of the frozen prediction."""
import csv
import json
import numpy as np
from numpy.linalg import norm
from geometry import HERE, RADIUS, Scene, site, normal, local_velocity
from coefficients import KEYS, solve
from station import station

def read(name):
    return json.loads((HERE/name).read_text())
def run():
    a=read('orbit_check.json')
    b=read('ccd_check.json')['gaia']
    assert norm(np.array(a['inpop_gaia']['offset_km'])-a['fine_grid']['offset_km'])<.0002
    assert abs(a['inpop_gaia']['cross_km'])<.05
    assert -.9<a['inpop_gaia']['along_km']<-.7
    assert a['inpop_none']['cross_km']>40.
    assert b['ccd_count']==531 and b['transits']==74
    assert b['earth_reconstruction_km_median']<1.e-5
    assert abs(b['diagonal']['correction_cross_along_km'][0])<.01
    assert .8<b['diagonal']['jackknife_sigma_cross_along_km'][0]<.85
    q=read('uncertainty.json')
    assert .32<q['dr4']['plus_JPL']['sigma_cross_km']<.34
    assert .29<q['map_timing']['apparent_separation_matching_sec']<.30
    assert q['controls_DR4_minus_DR3']['within_0.2_G_and_None_colour']['n_control']==215
    c=read('coefficients.json')['coefficients']
    C=np.array([c[k] for k in KEYS])
    assert C.shape==(14,4,10)
    assert read('coefficients_validation.json')['summary']['max_vector_error_dr4_m']<.01
    track=list(csv.DictReader((HERE/'skytrack.csv').open()))
    assert len(track)==605
    assert len(read('skytrack.geojson')['features'])==4
    for r in track[::9]:
        t=float(r['elapsed_s'])
        sc=Scene(t)
        for label,expected in [('',0.),('positive_edge_',-RADIUS),('negative_edge_',RADIUS)]:
            if not r[label+'lon_deg']:continue
            p=site(float(r[label+'lon_deg']),float(r[label+'lat_deg']))
            impact=sc.residual(p)@normal(local_velocity(t,p))
            assert abs(impact-expected)<.0001
            t1,b1,_=solve(C,0.,p)
            assert abs(t1-t)<.0001 and abs(b1-expected)<.0001
    example=station(-2.908103829,51.586937509)
    assert example['utc_of_geometric_nearest_pass']=='2026-12-27T06:28:18.000Z'
    assert abs(example['geometric_duration_s']-.4143705)<1e-6
    page=station(-2.856032325,51.530350692)
    assert abs(page['center_minus_site_cross_km']-1.693621)<.00001
    print('Orbit, astrometry, tabulated center and both tangent edges, coefficients and station checks passed.')
if __name__=='__main__': run()
