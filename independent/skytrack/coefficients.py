"""Local Chebyshev-in-time, affine-in-site surrogate of the full sky geometry."""
import json
import numpy as np
from numpy.linalg import norm
from numpy.polynomial.chebyshev import chebvander,chebval
from geometry import (Scene, DAY, C, R, HERE, PV, DEG, RAD, basis, normal, unit, geod,
                      xyz, site, local_velocity, limb_times, published, local_closest, RADIUS)
from uncertainty import convert,star_covariance,orbit_covariance

SIZE=480.
ORDER=9
KEYS=['dr4_E_km','dr4_N_km','dr3_E_km','dr3_N_km','range_km',
      'star_X','star_Y','star_Z','sun_X','sun_Y','sun_Z','moon_X','moon_Y','moon_Z']
def quantities(sc,sc3,p):
    r=sc.to_earth.T@p
    obs=sc.earth+r
    _,_,a,s,d,_=sc.sight(r)
    star=sc.to_earth@sc.apparent(s,r)
    sun=sc.to_earth@sc.apparent(unit(PV['sun'](sc.sec-norm(obs-sc.sun)/C)-obs),r)
    m=PV['moon'](sc.sec)
    lunar_vector=PV['moon'](sc.sec-norm(m-obs)/C)-obs
    moon=sc.to_earth@sc.apparent(unit(lunar_vector),r)*norm(lunar_vector)
    return np.r_[basis(s)@(a-s)*d,sc3.residual(p),d,star,sun,moon]
def affine(t):
    sc,sc3=Scene(t),Scene(t,'dr3')
    center=quantities(sc,sc3,np.zeros(3))
    response=np.array([.5*(quantities(sc,sc3,p)-quantities(sc,sc3,-p)) for p in np.eye(3)*R])
    return np.vstack([center,response])
def fit():
    n=64
    z=np.cos(np.pi*(np.arange(n)+.5)/n)
    values=np.array([affine(t) for t in z*SIZE])
    V=chebvander(z,ORDER)
    coeffs=np.linalg.lstsq(V,values.reshape(n,-1),rcond=None)[0].reshape(ORDER+1,4,len(KEYS))
    return np.moveaxis(coeffs,0,-1).transpose(1,0,2)
def approx(coeffs,t,p):
    site4=np.r_[1.,p/R]
    w=coeffs.transpose(0,2,1)@site4
    return chebval(t/SIZE,w.T)
def solve(coeffs,t,p,dr=4):
    idx=slice(0,2) if dr==4 else slice(2,4)
    f=lambda s:approx(coeffs,s,p)[idx]
    for _ in range(5):
        b=f(t)
        v=(f(t+.25)-f(t-.25))/.5
        t-=b@v/(v@v)
    return t,f(t)@normal(v),v

def validate(coeffs):
    rng=np.random.default_rng(121716)
    tests=[]
    for t in np.linspace(-SIZE,SIZE,401):
        lon,lat,h=rng.uniform(-180,180),DEG(np.arcsin(rng.uniform(-1,1))),rng.uniform(-500,12000)
        tests.append((t,site(lon,lat,h)))
    t1,t2=limb_times()
    for t in np.linspace(t1+.01,t2-.01,150):
        sc=Scene(t)
        p=sc.center()
        tests.append((t,p))
        tests.append((t,site(*geod(p)[:2],rng.uniform(-100,4000))))
        q=published(t)
        if q is not None:tests.append((t,q))
    errs=[]
    for t,p in tests:
        sc,sc3=Scene(t),Scene(t,'dr3')
        a=quantities(sc,sc3,p)
        b=approx(coeffs,t,p)
        up=xyz(*geod(p)[:2])
        alt=lambda q:DEG(np.arcsin(np.clip(unit(q)@up,-1.,1.)))
        errs.append([norm(a[:2]-b[:2])*1000,norm(a[2:4]-b[2:4])*1000,
                     abs(a[4]-b[4])*1000,*[abs(alt(a[i:i+3])-alt(b[i:i+3]))*3600 for i in (5,8,11)]])
    errs=np.array(errs)
    checks=[]
    for t in [-280.,-150.,-120.,-90.,0.,230.]:
        sc=Scene(t)
        p=sc.center()
        for kind,q in [('nominal',p),('published',published(t))]:
            for dr in (3,4):
                t0,b0,v0=local_closest(q,dr=f'dr{dr}',t_guess=t)
                t1,b1,v1=solve(coeffs,0.,q,dr)
                checks.append({'t':t,'dr':dr,'site':kind,'ecef_km':q,'true_t_s':t0,'true_b_km':b0,
                               'approx_t_s':t1,'approx_b_km':b1,'speed_change_mm_s':norm(v1-v0)*1.e6})
    metrics={'samples':len(errs),'max_vector_error_dr4_m':errs[:,0].max(),'max_vector_error_dr3_m':errs[:,1].max(),
             'max_range_error_m':errs[:,2].max(),'max_abs_star_altitude_error_arcsec':errs[:,3].max(),
             'max_abs_sun_altitude_error_arcsec':errs[:,4].max(),'max_abs_moon_altitude_error_arcsec':errs[:,5].max(),
             'max_near_path_epoch_error_ms':max(abs(q['true_t_s']-q['approx_t_s']) for q in checks)*1000,
             'max_near_path_impact_error_m':max(abs(q['true_b_km']-q['approx_b_km']) for q in checks)*1000}
    assert metrics['max_vector_error_dr4_m']<.1
    assert metrics['max_near_path_epoch_error_ms']<.01
    return {'summary':metrics,'checks':checks}
def main():
    coeffs=fit()
    checks=validate(coeffs)
    obj={'epoch_utc':'2026-12-27T06:30:18Z','time_scale_s':SIZE,'radius_km':R,'order':ORDER,
         'convention':'Evaluate each array coefficient[j][k] with T_k(t/480), k=0..9, no half weight. Dot resulting four numbers with [1,ECEF_X/R,ECEF_Y/R,ECEF_Z/R], R=6378.137 km, WGS84 ECEF in km. Inputs t in UTC seconds since epoch, |t|<=480. For dr4 or dr3 use E,N km as body minus site in the ICRF tangent plane. For apparent airless altitude take asin(geodetic_up dot normalized ECEF star,sun,moon vector). Range is in km.',
         'combined_cov_dr4_mas2':star_covariance('dr4')+orbit_covariance(),
         'combined_cov_dr3_mas2':star_covariance('dr3')+orbit_covariance(),
         'coefficients':dict(zip(KEYS,coeffs))}
    (HERE/'coefficients.json').write_text(json.dumps(obj,indent=2,default=convert,allow_nan=False)+'\n')
    (HERE/'coefficients_validation.json').write_text(json.dumps(checks,indent=2,default=convert,allow_nan=False)+'\n')
    print(json.dumps(checks['summary'],indent=2,default=convert))
if __name__=='__main__':main()
