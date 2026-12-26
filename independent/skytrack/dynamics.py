"""Independent propagation of Gaia DR4 asteroid astrometric state and covariance.

Numerical check, not a replacement ephemeris. Uses no light curve or fit from
outside this model. The JPL output is compared only after Gaia propagation.
"""
import csv
import json
import re
import erfa
import numpy as np
from numpy.linalg import norm
from scipy.interpolate import make_interp_spline
from scipy.integrate import solve_ivp
from jplephem.spk import SPK
from geometry import AU, C, DAY, JD, MAS, DATA, HERE, BODY, Scene, basis, unit, normal, V_ICRF, jpltable
KMS=AU/DAY
CAU=C/KMS
BASE=2455197.5
SCALE=1-erfa.ELB
I=np.eye(3)
# Table 12.9, DR4, by MPC number, in 10^-12 M_sun. Pluto below.
GAIA={1:472.,2:103.,3:13.5,4:130.,6:5.78,7:6.14,10:41.90,15:15.70,16:12.20,29:6.44,31:8.95,
      52:12.90,65:7.34,87:7.44,88:5.38,107:5.63,324:5.08,451:5.78,511:15.3,532:5.94,624:5.,704:16.3}
def read_inpop(scale='TDB'):
    s=(DATA/f'inpop19a_{scale}_m100_p100.header').read_text()
    names=s.split('GROUP 1040')[1].split('GROUP 1041')[0].split()[1:]
    nums=s.split('GROUP 1041')[1].split('GROUP 1050')[0].split()[1:]
    return dict(zip(names,[float(v.replace('D','E')) for v in nums]))
def asteroid_catalogue():
    tab={}
    for f in ['orbit.csv','astraea.csv']:
        for r in csv.DictReader((DATA/f).open()):
            vec=lambda key:np.fromstring(r[key].strip('()'),sep=',')
            v=vec('h_state_vector')
            C0=np.zeros((6,6))
            C0[np.triu_indices(6)]=vec('h_state_vector_var_covar_matrix')
            C0+=np.triu(C0,1).T
            t=erfa.tcbtdb(BASE,float(r['epoch_state_vector']))[1]
            # TCB-compatible position and TDB-compatible position differ
            # by (1-L_B). Velocities in au/d are invariant.
            A=np.diag([SCALE]*3+[1.]*3)
            tab[int(r['number_mp'])]=(t,A@v,A@C0@A.T)
    return tab
def get_gm():
    s=(DATA/'gm_de440.tpc').read_text()
    return {int(n):float(v.replace('D','E'))*DAY**2/AU**3 for n,v in
            re.findall(r'BODY(\d+)_GM\s*=\s*\(\s*([0-9.+DE\-]+)',s)}
def eph(kind='inpop',step=1.):
    if kind=='inpop':
        k=SPK.open(DATA/'inpop19a_excerpt.bsp')
        gm=read_inpop()
        mu=gm['GM_Sun']
        # Planet barycentres include natural satellites; resolve Earth and Moon.
        a=np.array([gm['GM_'+j] for j in ('Mer','Ven','Mar','Jup','Sat','Ura','Nep')]+
                   [mu*7340.e-12,gm['GM_EMB']/(1+1/gm['EMRAT']),gm['GM_EMB']/(1+gm['EMRAT'])])
    else:
        k=SPK.open(DATA/'de440s_excerpt.bsp')
        gm=get_gm()
        mu=gm[10]
        a=np.array([gm[i] for i in [1,2,4,5,6,7,8,9,399,301]])
    ts=np.arange(1430.,6221.,step)
    def pv(i,j):
        r,v=k[i,j].compute_and_differentiate(BASE,ts)
        return np.hstack((r.T,v.T))/AU
    sun=pv(0,10)
    if kind=='inpop':
        earth=pv(0,399)
        moon=earth+pv(399,301)
    else:
        emb=pv(0,3)
        earth=emb+pv(3,399)
        moon=emb+pv(3,301)
    y=np.stack([pv(0,j)-sun for j in [1,2,4,5,6,7,8,9]]+[earth-sun,moon-sun],axis=1)
    k.close()
    inter=make_interp_spline(ts,y[:,:,:3],k=7)
    solar=make_interp_spline(ts,sun[:,:3],k=7)
    return mu,inter,a,solar

def grav(p,v,x,gm,mu,stm=False):
    """Heliocentric acceleration and point-mass state partials in au/day."""
    r=norm(p)
    dr=x-p
    dr2=np.einsum('ij,ij->i',dr,dr)
    x2=np.einsum('ij,ij->i',x,x)
    q=gm*dr2**(-1.5)
    g=mu/r**3
    f=4*mu/r-v@v
    h=f*p+4*(p@v)*v
    a=-g*p+q@dr-(gm*x2**(-1.5))@x+g/CAU**2*h
    if not stm:return a
    D=g*(3*np.outer(p,p)/r**2-I)+(dr.T*(3*q/dr2))@dr-I*q.sum()
    D+=g/CAU**2*(f*I-4*g*np.outer(p,p)+4*np.outer(v,v)-3*np.outer(h,p)/r**2)
    V=g/CAU**2*(-2*np.outer(p,v)+4*np.outer(v,p)+4*(p@v)*I)
    return a,D,V

def perturbers(catalog,planets,start,end,step=4.):
    mu,path,a,_=planets
    ids=[i for i in catalog if i!=5549]
    ti=2500.
    def dot(t,y):return np.r_[y[3:],grav(y[:3],y[3:],path(t),a,mu)]
    initial=[]
    for i in ids:
        t,y,_=catalog[i]
        res=solve_ivp(dot,(t,ti),y,method='DOP853',rtol=2e-12,atol=1e-14)
        assert res.success
        initial.append(res.y[:,-1])
    def rhs(t,Y):
        y=Y.reshape(-1,6)
        p,v=y[:,:3],y[:,3:]
        x=path(t)
        dr=x[None,:,:]-p[:,None,:]
        dr2=np.einsum('ijk,ijk->ij',dr,dr)
        x2=np.einsum('ij,ij->i',x,x)
        r=norm(p,axis=1,keepdims=True)
        g=mu/r**3
        f=4*mu/r-(v*v).sum(axis=1,keepdims=True)
        h=f*p+4*(p*v).sum(axis=1,keepdims=True)*v
        accel=-g*p+np.einsum('ij,ijk->ik',a*dr2**(-1.5),dr)-(a*x2**(-1.5))@x+g/CAU**2*h
        return np.hstack((v,accel)).ravel()
    u=np.ravel(initial)
    def integrate(t):
        out=solve_ivp(rhs,(t[0],t[-1]),u,t_eval=t,method='DOP853',rtol=1e-11,atol=1e-13)
        assert out.success
        return out.y.T.reshape(len(t),len(ids),6)
    tm=np.arange(ti,start-step,-step); tp=np.arange(ti,end+step,step)
    y=np.concatenate([integrate(tm)[:0:-1],integrate(tp)])
    return ids,make_interp_spline(np.r_[tm[:0:-1],tp],y[:,:,:3],k=7)

def integrate(state,t_end,planets,pert,model='gaia',cov=False,rtol=5e-14,maxstep=7.):
    t0,y0,C0=state
    mu,path,a,_=planets
    ids,p_asteroids=pert
    m=dict(GAIA)
    if model=='byname': m[5]=m.pop(6);m[6]=m.pop(7)
    if model=='none':m={}
    if model=='jpl16':
        m={i-2000000:x*1e12/mu for i,x in get_gm().items() if i>=2000000 and i!=2000433}
    gm=np.r_[a,np.array([m.get(i,0.)*mu*1e-12 for i in ids])]
    def rhs(t,y):
        x=np.vstack((path(t),p_asteroids(t)))
        p,v=y[:3],y[3:6]
        if not cov:return np.concatenate((v,grav(p,v,x,gm,mu)))
        acc,A,B=grav(p,v,x,gm,mu,True)
        phi=y[6:].reshape(6,6)
        return np.concatenate((v,acc,phi[3:].ravel(),(A@phi[:3]+B@phi[3:]).ravel()))
    if cov: y0=np.r_[y0,np.eye(6).ravel()]
    res=solve_ivp(rhs,(t0,t_end),y0,method='DOP853',rtol=rtol,atol=2.e-16,max_step=maxstep,dense_output=True)
    assert res.success
    return res.sol

def compare(sol,C0=None):
    scene=Scene(0.)
    a,s,an,sn,d,l=scene.sight()
    te=JD-BASE+scene.tdb-l/DAY
    ss=scene.sec-l
    from geometry import PV
    obs=scene.earth
    # Register both heliocentric predictions at the same physical emission
    # time, then account for their differing photon travel times.
    o=BODY(ss)
    y=sol(te)
    p=AU*y[:3]+PV['sun'](ss)
    v=KMS*y[3:6]+PV['sun'](ss,1)
    light_factor=I-np.outer(v,a)/(C+a@v)
    jac=basis(sn)@light_factor
    offset=jac@(p-o)
    along=unit(V_ICRF)
    cross=normal(V_ICRF)
    out={'offset_km':offset,'offset_mas':offset/d/MAS,'cross_km':cross@offset,
         'along_km':along@offset,'delta_t_s':-(along@offset)/norm(V_ICRF),
         'radial_offset_km':a@(p-o),'te_tdb':te+BASE}
    if C0 is not None:
        M=jac@y[6:].reshape(6,6)[:3]*AU
        V=M@C0@M.T
        out.update(cov_xy_km2=V,sigma_cross_km=np.sqrt(cross@V@cross),sigma_along_km=np.sqrt(along@V@along),
                   sigma_axes_mas=np.sqrt(np.linalg.eigvalsh(V))/d/MAS)
    return out

def arr(x):
    if isinstance(x,np.ndarray):return x.tolist()
    return float(x)
def main():
    cat=asteroid_catalogue()
    state=cat[5549]
    earlier=jpltable('jpl_helio.json')
    times=np.array([float(x[0])-BASE for x in earlier])
    jvec=np.array([x[2:8] for x in earlier],float)
    start=times.min()
    end=JD-BASE+1.
    print('tcbdiff seconds',DAY*(2688.-state[0]),'state covariance eigenvalues',np.linalg.eigvalsh(state[2]),flush=True)
    print('GM scale ratio',(read_inpop('TCB')['GM_Sun']*SCALE/read_inpop()['GM_Sun']-1),flush=True)
    out={}
    for kind in ['inpop','de440']:
        planets=eph(kind)
        pert=perturbers(cat,planets,start,end)
        for model in (['gaia','byname','none','jpl16'] if kind=='inpop' else ['gaia','jpl16']):
            label=kind+'_'+model
            full=label=='inpop_gaia'
            solution=integrate(state,end,planets,pert,model,full)
            out[label]=compare(solution,state[2] if full else None)
            print(label,out[label],flush=True)
            if full:
                back=integrate(state,start,planets,pert,model)
                y=np.array([(back if t<state[0] else solution)(t)[:6] for t in times])
                diff=(y*np.array([AU]*3+[KMS]*3)-jvec)
                with (HERE/'orbit_residuals.csv').open('w') as f:
                    w=csv.writer(f)
                    w.writerow(['JD_TDB','dx_km','dy_km','dz_km','dvx_km_s','dvy_km_s','dvz_km_s'])
                    w.writerows(np.column_stack([times+BASE,diff]))
                sampled=np.arange(1800.,end,1.)
                d=norm(pert[1](sampled)-np.array([(back if t<state[0] else solution)(t)[:3] for t in sampled])[:,None,:],axis=2)
                closest_idx=np.unravel_index(np.argmin(d),d.shape)
                out['closest_perturber']={'number':pert[0][closest_idx[1]],'separation_au':d.min()}
                print('Closest perturber',out['closest_perturber'],'range of model errors',norm(diff[:,:3],axis=1)[::5],flush=True)
                # Differential check against central finite differences of state positions.
                r=state[1][:3];v=state[1][3:];x=planets[1](state[0]);a=planets[2];mu=planets[0]
                _,A,B=grav(r,v,x,a,mu,True)
                g=lambda p,w:grav(p,w,x,a,mu)
                da=np.column_stack([(g(r+1e-5*e,v)-g(r-1e-5*e,v))/2e-5 for e in I])
                db=np.column_stack([(g(r,v+1e-4*e)-g(r,v-1e-4*e))/2e-4 for e in I])
                out['jacobian_max_abs_error']=[np.max(abs(da-A)),np.max(abs(db-B))]
                fine=eph('inpop',.5)
                fine_pert=perturbers(cat,fine,start,end,2.)
                out['fine_grid']=compare(integrate(state,end,fine,fine_pert,model,False,3.e-14,3.))
                print('fine grid',out['fine_grid'],flush=True)
            # Propagate the JPL state near the reference epoch for a control.
            if full or label=='de440_jpl16':
                i=np.argmin(abs(times-state[0]))
                js=times[i],jvec[i]/np.array([AU]*3+[KMS]*3),None
                jsol=integrate(js,end,planets,pert,model)
                out[label+'_JPL_seed']=compare(jsol)
                print(label+'_JPL_seed',out[label+'_JPL_seed'],flush=True)
    (HERE/'orbit_check.json').write_text(json.dumps(out,default=arr,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
