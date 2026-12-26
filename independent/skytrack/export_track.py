"""Export center and circular tangencies at UTC epochs, WGS84 height zero."""
import csv
import json
import numpy as np
from numpy.linalg import norm
from scipy.optimize import brentq
from geometry import (HERE, RADIUS, HV, Scene, normal, geod, utc, limb_times, local_velocity,
                      local_closest, published, AU, xyz, basis, site, unit)
from uncertainty import convert, orbit_covariance, star_covariance, project_cov
from station import sensitivity

def edge(sc,n,side):
    # The offset changes the tangent location, and therefore the local
    # terrestrial velocity. Iterate the normal to enforce p dot v = 0.
    u=n
    for _ in range(3):
        er=sc.center(side*RADIUS*u)
        if er is None:return (None,None)
        v=local_velocity(sc.t,er)
        u=normal(v)
    d=sc.residual(er)
    assert abs(norm(d)-RADIUS)<.00002 and abs(d@unit(v))<.0002
    return tuple(geod(er)[:2])
def row(t,cov):
    sc=Scene(t)
    p=sc.center()
    v=local_velocity(t,p)
    n=normal(v)
    c=sc.circumstances(p)
    c.pop('height_m')
    gradient=sensitivity(sc,p,v)
    f=gradient['surface_km_per_plane_km']
    lonP,latP=edge(sc,n,1)
    lonM,latM=edge(sc,n,-1)
    q=published(t)
    if q is not None:
        # This is at the *published* point at its own map epoch.
        tx,b,vp=local_closest(q,t_guess=t)
        g=sensitivity(Scene(tx),q,vp)['surface_km_per_plane_km']
        pub=(geod(q)[0],geod(q)[1],tx-t,b,b*g)
    else:pub=(None,)*5
    d=sc.sight()[4]
    sig=project_cov(cov,v,d)
    a={'utc':utc(t),'elapsed_s':t,**c,
       'v_E_km_s':v[0],'v_N_km_s':v[1],'speed_km_s':norm(v),'n_E':n[0],'n_N':n[1],
       'surface_km_per_plane_km':f,'nominal_central_duration_s':2*RADIUS/norm(v),
       'positive_edge_lon_deg':lonP,'positive_edge_lat_deg':latP,
       'negative_edge_lon_deg':lonM,'negative_edge_lat_deg':latM,
       'formal_sigma_cross_plane_km':sig['sigma_cross_km'],'formal_sigma_t_s':sig['sigma_epoch_s'],
       'formal_sigma_cross_surface_km':sig['sigma_cross_km']*f,
       'page_lon_deg':pub[0],'page_lat_deg':pub[1],'delta_t_at_page_site_s':pub[2],
       'cross_at_page_site_km':pub[3],'approx_cross_at_page_site_surface_km':pub[4]}
    return {k:round(float(x),9) if x is not None and k!='utc' else x for k,x in a.items()}
def line(rows,desc,prefix):
    coords=[[r[prefix+'lon_deg'],r[prefix+'lat_deg']] for r in rows if r[prefix+'lat_deg'] is not None]
    return {'type':'Feature','properties':{'label':desc,'model':'JPL #65 + Gaia DR4' if prefix!='page_' else 'GaiaMoons 121716 reconstructed from page constants'},
            'geometry':{'type':'LineString','coordinates':coords}}
def summary():
    t1,t2=limb_times()
    info={'limb_utc':[utc(t1),utc(t2)],'limb_t_s':[t1,t2]}
    def where(t):
        sc=Scene(t)
        return sc.circumstances(sc.center())
    for alt in (-18.,-12.,-6.,0.):
        t=brentq(lambda t:where(t)['sun_alt_deg']-alt,-240.,100.)
        info[str(int(alt))]={'utc':utc(t),'elapsed_s':t,**where(t)}
    (HERE/'twilight.json').write_text(json.dumps(info,indent=2,default=convert,allow_nan=False)+'\n')
    return t1,t2
def main():
    t1,t2=summary()
    cov=star_covariance('dr4')+orbit_covariance()
    times=np.unique(np.r_[np.arange(np.ceil(t1),np.floor(t2)+1),t1+np.array([.001,.01,.1,.5]),t2-np.array([.001,.01,.1,.5])])
    rows=[row(float(t),cov) for t in times]
    with (HERE/'skytrack.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    geo={'type':'FeatureCollection','features':[line(rows,desc,prefix) for desc,prefix in [
          ('Center • height 0 m',''),('NE tangent • 6.593 km circle','positive_edge_'),
          ('SW tangent • 6.593 km circle','negative_edge_'),('Published map center','page_')]]}
    (HERE/'skytrack.geojson').write_text(json.dumps(geo,ensure_ascii=False,allow_nan=False)+'\n')
    print(len(rows),'track points')
if __name__=='__main__':main()
