"""Offline single-station calculator. Positive impact means center NE of site."""
import argparse
import json
import numpy as np
from numpy.linalg import norm
from geometry import (Scene, RADIUS, DEG, site, geod, xyz, basis, normal, unit,
                      utc, local_closest, local_velocity, radius_contacts)
from uncertainty import orbit_covariance, star_covariance, project_cov, convert

def sensitivity(scene,p,v):
    """Signed crossing gradient and local ground distance per km of sky plane."""
    lon,lat,_=geod(p)
    tangent=basis(xyz(lon,lat))
    n=normal(v)
    eps=.1
    g=np.array([n@(scene.residual(p+eps*w)-scene.residual(p-eps*w))/(2*eps) for w in tangent])
    out={'positive_ground_normal_EN':-unit(g),'surface_km_per_plane_km':1/norm(g),
         'd_impact_per_km_height':n@(scene.residual(p+eps*xyz(lon,lat))-scene.residual(p-eps*xyz(lon,lat)))/(2*eps)}
    return out

def station(lon,lat,height_m=0.,dr='dr4',diameter=2.*RADIUS):
    if not np.all(np.isfinite([lon,lat,height_m,diameter])): raise ValueError('Use finite inputs.')
    if not -180<=lon<=180 or not -90<=lat<=90:raise ValueError('Longitude and latitude are in degrees.')
    if not -500<=height_m<=12000:raise ValueError('Height must be a terrestrial WGS84 ellipsoidal height in metres.')
    if not 0<diameter<100:raise ValueError('Use a positive terrestrial-shadow diameter under 100 km.')
    p=site(lon,lat,height_m)
    t,b,v=local_closest(p,dr)
    sc=Scene(t,dr)
    info=sc.circumstances(p)
    cov=project_cov(star_covariance(dr)+orbit_covariance(),v,info['range_km'])
    gradient=sensitivity(sc,p,v)
    n=normal(v)
    visible=info['star_alt_deg']>0
    contacts=radius_contacts(p,t,b,v,dr,diameter/2) if visible and abs(b)<diameter/2 else None
    return {'model':f'JPL#65 + Gaia {dr.upper()}','utc_of_geometric_nearest_pass':utc(t),
            'elapsed_s_from_063018':t,'above_geometric_horizon':bool(visible),**info,
            'center_minus_site_cross_km':b,'shadow_velocity_EN_km_s':v,'speed_km_s':norm(v),
            'positive_normal_EN':n,**gradient,'formal_only':cov,'adopted_diameter_km':diameter,
            'nominal_point_star_overlap':bool(contacts),
            'geometric_contacts_utc':[utc(x) for x in contacts] if contacts else None,
            'geometric_duration_s':contacts[1]-contacts[0] if contacts else None,
            'caveat':'Single circular silhouette about the ephemeris center. No correction for terrain, refraction, diffraction, exposure, or the physical offset of that center. Formal errors exclude systematic effects.'}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--lon',type=float,required=True,help='WGS84 longitude in degrees, east positive')
    p.add_argument('--lat',type=float,required=True,help='WGS84 geodetic latitude in degrees, north positive')
    p.add_argument('--height-m',type=float,default=0.,help='WGS84 ellipsoid height in m (default 0)')
    p.add_argument('--dr',choices=['dr3','dr4'],default='dr4')
    p.add_argument('--diameter-km',type=float,default=2*RADIUS)
    a=p.parse_args()
    print(json.dumps(station(a.lon,a.lat,a.height_m,a.dr,a.diameter_km),default=convert,indent=2,allow_nan=False))
