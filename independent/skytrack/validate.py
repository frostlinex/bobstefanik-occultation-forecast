"""Independent stored Horizons rows versus propagated observer positions."""
import csv
import json
import numpy as np
import erfa
from numpy.linalg import norm
from geometry import (AU, C, MAS, DAY, DATA, HERE, HV, H0, MAP, R, CTX, OBSROWS, Scene,
                      xyz, radec, site, geod, unit, basis, delta, normal, jpltable, utc,
                      local_closest, local_velocity, published, make_star, limb_times)
from uncertainty import convert
from station import station, sensitivity

EPOCHS=(-280,-150,-120,-90,0,230)
def test_vectors(t):
    r=jpltable(f'topo_{t:+d}.json')
    manifest=json.loads((DATA/f'topo_{t:+d}.request.json').read_text())
    llh=[float(v) for v in manifest['params']['SITE_COORD'].strip("'").split(',')]
    p=site(*llh)
    errors=[]
    for step,row in enumerate(r,-1):
        sc=Scene(t+step)
        r_icrf=sc.to_earth.T@p
        a,s,an,sn,d,l=sc.sight(r_icrf)
        h=xyz(*map(float,row[3:5]))
        obs=sc.earth+r_icrf
        nh=sc.natural(h,obs,obs+float(row[7])*AU*h)
        errors.append({'utc':utc(t+step),'our_minus_H1_mas':delta(a,h),
                       'range_difference_m':(d-float(row[7])*AU)*1000,
                       'H1_plus_bending_minus_natural_star_mas':delta(nh,sn)})
    sc=Scene(t)
    r_icrf=sc.to_earth.T@p
    a,s,an,sn,d,l=sc.sight(r_icrf)
    v=local_velocity(t,p)
    n=normal(v)
    q=published(t)
    tx,b,vp=local_closest(q,t_guess=t)
    cp=sensitivity(Scene(tx),q,vp)
    # The same signed plane vector expressed in GCRS, ITRS and rotated
    # true-equinox east-north components; all represent the same direction.
    ng=basis(sn).T@n
    nfix=sc.to_earth@ng
    ntod=basis(sc.pn@sn)@(sc.pn@ng)
    center=sc.center()
    tdr3,bdr3,_=local_closest(p,dr='dr3',t_guess=t)
    return {'utc':utc(t),'elapsed_s':t,
            'site_lon_deg_lat_deg_height_m':llh,'ecef_xyz_km':p,'gcrs_xyz_km':r_icrf,
            'observer_bcrs_approx_km':sc.earth+r_icrf,
            'star_astrometric_icrf_deg':radec(s),'target_astrometric_icrf_deg':radec(a),
            'star_natural_unit_icrf':sn,'site_projected_ENZ_km':np.r_[basis(sn)@r_icrf,sn@r_icrf],
            'velocity_EN_km_s':v,'positive_cross_unit_EN':n,'positive_cross_unit_GCRS':ng,
            'positive_cross_unit_ECEF':nfix,'positive_cross_unit_EN_of_date':ntod,
            'ground_sensitivity':sensitivity(sc,p,v),
            'published_site_lon_lat_height':geod(q),'DR4_time_minus_published_s_at_published_site':tx-t,
            'DR4_minus_published_cross_km_at_published_site':b,
            'DR4_minus_published_approx_ground_cross_km':b*cp['surface_km_per_plane_km'],
            'DR3_minus_DR4_time_s_at_test_site':tdr3-t,'DR3_minus_DR4_cross_km_at_test_site':bdr3,
            'center_roundtrip_m':norm(p-center)*1000,'center_impact_residual_m':norm(sc.residual(p))*1000,
            'direct_Horizons':errors}
def run():
    h=[]
    for t,row in zip(range(-540,541,60),OBSROWS):
        sc=Scene(t)
        a,s,an,sn,d,l=sc.sight()
        h.append({'utc':utc(t),'our_minus_H1_mas':delta(a,xyz(*map(float,row[4:6]))),
                  'range_difference_m':(d-float(row[10])*AU)*1000})
    v=[test_vectors(t) for t in EPOCHS]
    top=[e for r in v for e in r['direct_Horizons']]
    maxi=lambda tab,key:float(np.max(np.abs([x[key] for x in tab])))
    metrics={'geocentric_max_abs_H1_component_mas':maxi(h,'our_minus_H1_mas'),
             'geocentric_max_range_m':maxi(h,'range_difference_m'),
             'topocentric_max_abs_H1_component_mas':maxi(top,'our_minus_H1_mas'),
             'topocentric_max_range_m':maxi(top,'range_difference_m'),
             'max_center_residual_m':maxi(v,'center_impact_residual_m'),
             'max_center_roundtrip_m':maxi(v,'center_roundtrip_m')}
    assert len(h)==19 and len(top)==18
    assert metrics['topocentric_max_abs_H1_component_mas']<.002
    assert metrics['geocentric_max_abs_H1_component_mas']<.002
    assert metrics['max_center_roundtrip_m']<.001
    assert metrics['topocentric_max_range_m']<.2
    assert metrics['max_center_residual_m']<.001
    # Cross-validate PM, parallax, perspective against SOFA/ERFA pmpx.
    sc=Scene(0.)
    for dr in ['dr3','dr4']:
        q=CTX[dr]
        t=(2461401.5+sc.tcb-2451545)/365.25+2000-q['ref_epoch']
        a,b=np.deg2rad([q['ra'],q['dec']])
        s=erfa.pmpx(a,b,q['pmra']*MAS/np.cos(b),q['pmdec']*MAS,
                    q['parallax']/1000,q['radial_velocity'],t,sc.earth/AU)
        diff=norm(delta(s,make_star(q,sc.earth,sc.tcb)))
        assert diff<.00001
        metrics[dr+'_star_vs_pmpx_mas']=diff
    # A site to the NE sees a negative center-minus-site impact.
    t=-120.
    sc=Scene(t)
    p=sc.center()
    v0=local_velocity(t,p)
    llh=geod(p)
    info=sensitivity(sc,p,v0)
    tangent=basis(xyz(*llh[:2]))
    for sign in (-1.,1.):
        shifted=geod(p+sign*(tangent.T@info['positive_ground_normal_EN'])*info['surface_km_per_plane_km'])
        test=station(*shifted[:2])
        assert abs(test['center_minus_site_cross_km']+sign)<.001
        assert test['nominal_point_star_overlap']
    assert not station(-124.,33.)['above_geometric_horizon']
    assert not station(-3.,53.)['nominal_point_star_overlap']
    out={'units':'ICRF east and north tangent components unless explicitly named. +cross = 90 deg counterclockwise from motion in the east,north plane. Positive impact means center lies NE of site.',
         'summary':metrics,'geocentric_checks':h,'station_vectors':v}
    (HERE/'verification.json').write_text(json.dumps(out,indent=2,default=convert,allow_nan=False)+'\n')
    print(json.dumps(metrics,indent=2,default=convert))
if __name__=='__main__':run()
