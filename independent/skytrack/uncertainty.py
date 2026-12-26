"""Formal instantaneous covariances and local matched-star diagnostics."""
import csv
import json
import numpy as np
from numpy.linalg import norm
from geometry import (CTX, OBSROWS, HERE, DATA, MAS, AU, RAD, DEG, Scene, HV, V_ICRF, H0, MAP, DAY,
                      H_RATE, xyz, basis, make_star, radec, delta, unit, normal, geo_closest)

def star_covariance(dr):
    cat=CTX[dr]
    keys=['ra','dec','parallax','pmra','pmdec','radial_velocity']
    sd=np.array([cat[k+'_error'] for k in keys])
    rho=np.eye(6)
    for j in range(5):
        for i in range(j):
            rho[i,j]=rho[j,i]=cat[keys[i]+'_'+keys[j]+'_corr']
    V=sd[:,None]*rho*sd[None,:]
    assert np.linalg.eigvalsh(V).min()>0
    s=Scene(0.,dr)
    star=make_star(cat,s.earth,s.tcb)
    B=basis(star)
    factor=[1/(3.6e6*np.cos(RAD(cat['dec']))),1/3.6e6,1.,1.,1.,10.]
    J=[]
    for key,step in zip(keys,factor):
        f=lambda a:make_star(dict(cat,**{key:cat[key]+step*a}),s.earth,s.tcb)
        J.append(B@(f(1.)-f(-1.))/(2*MAS*(10 if key=='radial_velocity' else 1)))
    J=np.array(J).T
    return J@V@J.T

def orbit_covariance():
    a,b,theta=map(float,OBSROWS[9][14:17])
    # +theta from increasing alpha* to increasing declination.
    u=np.array([np.cos(RAD(theta)),np.sin(RAD(theta))])
    w=normal(u)
    return (np.outer(u,u)*a*a+np.outer(w,w)*b*b)*(1000/3)**2

def project_cov(cov_mas2,velocity,d_km):
    A=np.array([normal(velocity),unit(velocity)])
    V=A@cov_mas2@A.T*(d_km*MAS)**2
    return {'sigma_cross_km':np.sqrt(V[0,0]),'sigma_along_km':np.sqrt(V[1,1]),
            'sigma_epoch_s':np.sqrt(V[1,1])/norm(velocity),
            'rho_cross_along':V[0,1]/np.sqrt(V[0,0]*V[1,1])}

def field():
    # Select same-source matches, excluding the occulted star. No absolute
    # correction is inferred from the inter-release changes.
    rows=list(csv.DictReader((DATA/'field.csv').open()))
    scene=Scene(0.)
    def geo(row,k):
        cat={a:float(row[a+k]) for a in ('ra','dec','pmra','pmdec','parallax')}
        cat['ref_epoch']=2016.0 if not k else 2017.5
        cat['radial_velocity']=0.
        return make_star(cat,scene.earth,scene.tcb)
    points=[]
    for r in rows:
        if r['source_id']==CTX['dr4']['source_id']:continue
        s=geo(r,'')
        t=geo(r,'4')
        points.append([float(r['gstar']),float(r['colour']),*(float(r[k+'4'])-float(r[k])
                        for k in ['pmra','pmdec','parallax']),*delta(t,s)])
    p=np.array(points)
    g0=CTX['dr4']['phot_g_mean_mag']
    c0=CTX['dr4']['bp_rp']
    out={}
    for span,col in [(.2,None),(.2,.3),(.5,None)]:
        m=(abs(p[:,0]-g0)<span)
        if col is not None:m&=(abs(p[:,1]-c0)<col)
        v=p[m,2:]
        med=np.median(v,axis=0)
        out[f'within_{span}_G_and_{col}_colour']={'n_control':int(m.sum()),'median':med,
                   'scaled_MAD':1.4826*np.median(abs(v-med),axis=0)}
    return out

def star_stats(dr):
    c=CTX[dr]
    V=star_covariance(dr)
    s=Scene(0.,dr)
    ast,star,na,ns,d,l=s.sight()
    bary=make_star(c,s.earth,s.tcb,False)
    pub=xyz(*MAP['star'])
    app=s.pn@s.apparent(ns)
    n=normal(V_ICRF)
    scale=d*MAS
    no_motion=make_star(c,s.earth,s.tcb,motion=False)
    diff=delta(star,bary)
    ld=delta(na,ast)-delta(ns,star)
    return {'star_id':c['source_id'],'ref_epoch':c['ref_epoch'],'years_elapsed':(2461401.5-2451545.+s.tcb)/365.25+2000-c['ref_epoch'],
            'parallax_mas':c['parallax'],'pm_mas_yr':[c['pmra'],c['pmdec']],'rv_km_s':c['radial_velocity'],
            'ruwe':c['ruwe'],'star_barycentric_deg':radec(bary),'star_geocentric_astrometric_deg':radec(star),
            'star_geocentric_true_equinox_deg':radec(app),
            'star_geocentric_minus_page_mas':delta(star,pub),
            'star_geocentric_minus_no_motion_mas':delta(star,no_motion),
            'star_annual_parallax_mas':diff,'omitting_parallax_moves_shadow_cross_km':n@diff*scale,
            'omitting_parallax_moves_shadow_along_km':unit(V_ICRF)@diff*scale,
            'omitting_motion_moves_shadow_cross_km':n@delta(star,no_motion)*scale,
            'differential_deflection_mas':ld,'omitting_deflection_moves_shadow_cross_km':-n@ld*scale,
            'star_sigma_mas':np.sqrt(np.diag(V)),'star_cov_mas2':V,
            'star_only':project_cov(V,V_ICRF,d),'plus_JPL':project_cov(V+orbit_covariance(),V_ICRF,d),
            'geo_angular_CA':geo_closest(dr)}
def map_timing():
    from scipy.optimize import brentq
    pub=xyz(*MAP['star'])
    app_pub=xyz(MAP['RAs'],MAP['DEs'])
    def offsets(t):
        s=Scene(t,planets=False)
        _,_,a,_,d,_=s.sight()
        return delta(s.pn@s.apparent(a),app_pub)*MAS*d-H0
    tc=brentq(lambda t:offsets(t)@HV,-1.,1.)
    s=Scene(tc,planets=False)
    sid=(RAD(MAP['lst'])-s.gast)/H_RATE+s.dut+tc
    s0=Scene(0,planets=False)
    a0,_,a,_,d,l=s0.sight()
    ap=s0.pn@s0.apparent(a)
    new=make_star(dict(CTX['dr3'],radial_velocity=0.),s0.earth,s0.tcb+.5)
    h1=xyz(*map(float,OBSROWS[9][4:6]))
    h2=xyz(*map(float,OBSROWS[9][6:8]))
    geo=Scene(0.)
    _,_,a,z,_,_=geo.sight()
    scale_only=(delta(geo.pn@a,geo.pn@z)-delta(geo.pn@geo.apparent(a),geo.pn@geo.apparent(z)))*MAS*d
    return {'apparent_separation_matching_sec':tc,'residual_xy_km':offsets(tc),
            'lst_match_if_DUT1_zero_sec':sid,'map_minus_dr3_zero_rv_halfday_extra_mas':delta(pub,new),
            'map_plane_closest_relative_to_its_epoch_s':-H0@HV/(HV@HV),
            'aberration_scale_omission_cross_difference_km':normal(HV)@scale_only,
            'at_label_IAU2006_solar_only_minus_H2_mas':delta(ap,h2),
            'at_label_H1_vs_vector_mas':delta(h1,a0),
            'tt_minus_utc_s':69.184,'tdb_minus_utc_s':s0.sec,'tcb_minus_tdb_s':(s0.tcb-s0.tdb)*DAY,
            'ut1_minus_utc_s':s0.dut,'geometric_range_km':d,'one_mas_km':d*MAS,
            'light_time_s':l,'fresnel_550nm_km':np.sqrt(d*5.5e-10/2)}
def convert(x):
    return x.tolist() if isinstance(x,np.ndarray) else float(x)
def main():
    D=Scene(0.).sight()[4]
    stats={'dr3':star_stats('dr3'),'dr4':star_stats('dr4'),'map_timing':map_timing(),
           'JPL_cov_mas2':orbit_covariance(),'JPL_only':project_cov(orbit_covariance(),V_ICRF,D),
           'control_columns':['pmra_mas_yr','pmdec_mas_yr','parallax_mas','east_event_mas','north_event_mas'],
           'controls_DR4_minus_DR3':field()}
    (HERE/'uncertainty.json').write_text(json.dumps(stats,default=convert,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
