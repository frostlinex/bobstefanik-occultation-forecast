"""Astrometric check only. Reproject Gaia's state to all CCD directions.

Linearized orbit sensitivity tests do not enter the nominal track. No published
residuals, light curves, shape parameters, or time-series magnitudes are used.
"""
import csv
import json
import numpy as np
import erfa
from numpy.linalg import norm
from scipy.linalg import block_diag
from geometry import AU, DATA, HERE, MAS, V_ICRF, PV, Scene, RAD, xyz, basis, normal, unit
from dynamics import (BASE, CAU, SCALE, KMS, I, asteroid_catalogue, eph, perturbers,
                      integrate, compare, arr)
def project(obs, t, sols, planets):
    """Gaia-direction model in TDB-compatible BCRS units. Aberration removed."""
    mu, x, gm, solar=planets
    sol=sols[0] if t<sols[2] else sols[1]
    sun=solar(t)
    leg=.01
    for _ in range(5):
        y=sol(t-leg)
        p=y[:3]+solar(t-leg)
        r=norm(p-obs)
        l=norm(p-sun)+norm(obs-sun)
        leg=r/CAU + 2*mu/CAU**3*np.log((l+r)/(l-r))
    v=y[3:6]+solar(t-leg,1)
    a=unit(p-obs)
    d=np.vstack([sun,x(t)+sun])
    deflectors=np.r_[1.,gm/mu]
    e=obs-d
    q=p-d
    apparent=erfa.ld(deflectors,np.broadcast_to(a,q.shape),
                     q/norm(q,axis=1)[:,None],e/norm(e,axis=1)[:,None],
                     norm(e,axis=1),1.e-8)
    nat=unit(a+np.sum(apparent-a,axis=0))
    B=basis(nat)
    J=B@(I-np.outer(v,a)/(CAU+a@v))@y[6:].reshape(6,6)[:3]/r/MAS
    return nat,J

def matrix(row,kind):
    sr=float(row['ra_error_'+kind])
    sd=float(row['dec_error_'+kind])
    cov=sr*sd*float(row['ra_dec_correlation_'+kind])
    return np.array([[sr*sr,cov],[cov,sd*sd]])
def linear_adjust(blocks,K,method):
    ns=[];bs=[]
    chi2=0.; count=0
    for rows in blocks.values():
        obs=np.concatenate([r[0] for r in rows])
        design=np.vstack([r[1] for r in rows])
        C=block_diag(*[r[2] for r in rows])
        if method=='common':
            # One common realization of the systematic error per transit.
            # Symmetric PSD roots preserve the shared tangent-plane orientation.
            roots=[]
            for row in rows:
                vals,vec=np.linalg.eigh(row[3])
                roots.append((vec*np.sqrt(np.maximum(vals,0)))@vec.T)
            roots=np.vstack(roots)
            C+=roots@roots.T
        elif method=='diagonal':
            C+=block_diag(*[r[3] for r in rows])
        L=np.linalg.cholesky(C)
        r=np.linalg.solve(L,obs)
        A=np.linalg.solve(L,design)
        ns.append(A.T@A);bs.append(A.T@r)
        chi2+=r@r;count+=len(obs)
    N=np.sum(ns,axis=0); b=np.sum(bs,axis=0)
    x=np.linalg.solve(N,b)
    shifts=[K@np.linalg.solve(N-ni,b-bi) for ni,bi in zip(ns,bs)]
    m=len(shifts)
    J=(m-1)/m*np.sum((np.array(shifts)-np.mean(shifts,axis=0))**2,axis=0)
    return {'correction_cross_along_km':K@x,
            'formal_sigma_cross_along_km':np.sqrt(np.diag(K@np.linalg.inv(N)@K.T)),
            'jackknife_sigma_cross_along_km':np.sqrt(J),
            'delete_one_max_change_km':np.max(abs(np.array(shifts)-K@x),axis=0),
            'chi2_before':chi2,'chi2_after':chi2-x@b,'nominal_degrees_of_freedom':count-6}
def test(model='gaia',kind='inpop'):
    rows=list(csv.DictReader((DATA/'sso_astrometry.csv').open()))
    catalog=asteroid_catalogue()
    state=catalog[5549]
    planets=eph(kind)
    pert=perturbers(catalog,planets,1770.,6210.)
    back=integrate(state,1780.,planets,pert,model,True)
    forth=integrate(state,6210.,planets,pert,model,True)
    sols=(back,forth,state[0])
    result=compare(forth,state[2])
    te=result['te_tdb']-BASE
    sc=Scene(0)
    a,s,an,sn,d,l=sc.sight()
    v=KMS*forth(te)[3:6]+PV['sun'](sc.sec-l,1)
    jac=basis(sn)@(I-np.outer(v,a)/(CAU*KMS+a@v))
    S=np.linalg.cholesky(state[2])
    K=np.vstack((normal(V_ICRF),unit(V_ICRF)))@jac@forth(te)[6:].reshape(6,6)[:3]@S*AU
    passes={}
    norms=[]; unscaled=[];resid=[]
    for r in rows:
        tid=r['transit_id']
        t=erfa.tcbtdb(BASE,float(r['epoch']))[1]
        y=np.array([float(r[k+'_gaia']) for k in 'xyz'])
        obs=SCALE*y
        geo=np.array([float(r[k+'_gaia_geocentric']) for k in 'xyz'])
        earth=planets[1](t)[8]+planets[3](t)
        norms.append(norm(SCALE*(y-geo)-earth)*AU)
        unscaled.append(norm(y-geo-earth)*AU)
        measured=xyz(float(r['ra']),float(r['dec']))
        pred,J=project(obs,t,sols,planets)
        residual=basis(pred)@(measured-pred)/MAS
        pa=RAD(float(r['position_angle_scan']))
        al=np.array([np.sin(pa),np.cos(pa)])
        resid.append(al@residual)
        passes.setdefault(tid,[]).append((residual,J@S,matrix(r,'random'),matrix(r,'systematic')))
    out={'model':model,'planet_ephemeris':kind,'ccd_count':len(rows),'transits':len(passes),
         'earth_reconstruction_km_median':np.median(norms),
         'earth_reconstruction_unscaled_km_median':np.median(unscaled),
         'along_scan_median_mas':np.median(resid),'along_scan_rms_mas':np.sqrt(np.mean(np.array(resid)**2)),
         'base_cross_along_km':np.array([result['cross_km'],result['along_km']])}
    for method in ['diagonal','common']:
        out[method]=linear_adjust(passes,K,method)
        out[method]['result_cross_along_km']=out[method]['correction_cross_along_km']+out['base_cross_along_km']
    return out

if __name__=='__main__':
    out={}
    for model in ['gaia','byname','jpl16']:
        out[model]=test(model)
        print(model,out[model],flush=True)
    (HERE/'ccd_check.json').write_text(json.dumps(out,indent=2,default=arr,allow_nan=False)+'\n')
