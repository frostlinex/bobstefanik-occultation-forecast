"""Reproducible station predictions for all dark encounters, including the model ensemble.
F(t,x) = shadow centre minus projected station. Units km on the ICRF tangent plane.
Approximate the smooth physical functions, not the contacts or station times.
"""
from occ_ground import *
from numpy.polynomial.chebyshev import chebvander
from scipy.optimize import brentq
SKY=Path('independent/skytrack')
def xyz(lon,lat,alt=0.):
 return erfa.gd2gc(1,np.asarray(lon)*D2R,np.asarray(lat)*D2R,np.asarray(alt))/1.e3
def up(lon,lat):
 return cart(lon,lat)
def rad(x):
 return np.arcsin(np.clip(x,-1.,1.))/D2R
def timeit(t,dt):
 return (Time(t,scale='utc')+dt*units.s).isot
def sample(k,v,dt):
 # All offsets are in the projection perpendicular to the star. Apply
 # v_ast/c to account for the changed emission time above the geocentre.
 g=geometry(k,dt+v)
 st=g['st'];B=tri(st)[:,:2,:]
 t=g['t'];rot=rotation(t)
 Q=B@trans(g['frame'])[:,:,:2]
 vel=mv(B,g['vel'])/C
 P=(vel[:,:,None]*st[:,None,:]-B)@trans(rot)
 X=mv(Q,g['xy'])
 H=np.concatenate([X[:,:,None],RE*P],axis=2)
 # Sky geometry. Moon parallax is topocentric. No terrain or refraction.
 T=t.tdb.jd;earth=bary(T,399)
 moon=mv(rot,bary(T,301)-earth)*AU
 sun=mv(rot,bary(T,10)-earth)*AU
 y=np.column_stack([mv(rot,st),sun,moon])
 models=[];aux=[]
 for key,model in variants().iterrows():
  sky,R1,R2,mu=relative(g,model)
  s=mv(Q,sky)
  models.append(s);aux.append([R1,R2,mu])
 return H,y,np.stack(models,axis=1),np.array(aux)
def make(k,row):
 t0=Time(row.utc,scale='utc')
 dif=-float(t0.isot.split('.')[-1])/1.e3
 if dif<-.5:dif+=1.
 epoch=(t0+dif*units.s).isot.split('.')[0]
 length=float(np.ceil((1.16*RE/row.geocentric_v+15.)/10.)*10.)
 if k==0:length=480.
 z=np.cos(np.pi*(np.arange(52)+.5)/52.)
 with use(k):
  p,y,s,aux=sample(k,dif,z*length)
  def cfit(x,d):
   Q=np.linalg.lstsq(chebvander(z,d),x.reshape(len(z),-1),rcond=None)[0]
   return Q.reshape((d+1,)+x.shape[1:])
  F=cfit(p,10);Y=cfit(y,10);S=cfit(s,5)
  grid=np.linspace(-1.,1.,81)
  h,c,x,_=sample(k,dif,grid*length)
  check=ch_error(F,h,grid),ch_error(Y,c,grid),ch_error(S,x,grid)
  # Sky frame interpolation tests separately for angles, range, and relative offsets.
  assert check[0]<.02 and check[2]<.001,(k,check)
  compare=None
  if k==0:
   # Substitute the independently evaluated topocentric JPL surrogate only
   # after checking agreement with our geocentric operator at 81 times.
   a=json.loads((SKY/'coefficients.json').read_text())
   assert a['epoch_utc'].rstrip('Z')==epoch and a['time_scale_s']==length
   J=np.stack([a['coefficients'][name] for name in ('dr4_E_km','dr4_N_km')]).transpose(2,0,1)
   err=np.einsum('ni,ijk->njk',chebvander(grid,len(J)-1),J)-h
   # Upper bound for any physical site, all tested times.
   bound=norm(err[:,:,0])+np.linalg.norm(err[:,:,1:],axis=(1,2))*1.01
   compare=float(bound.max())
   assert compare<.07,(compare,np.amax(abs(err),axis=(0,1)))
   F=J
 result=dict(index=int(k),epoch=epoch,length=length,source=str(row.source_id),g=row.g,dr4_ra=row.gaia_ra,dr4_dec=row.gaia_dec,pm=bool(row.pm),ruwe=float(row.ruwe) if np.isfinite(row.ruwe) else None,rv=bool(row.rv),public=int(row.public_id),formal=float(row.formal_cross_km) if np.isfinite(row.formal_cross_km) else None,delta=row.delta,vmag=row.vmag,land=bool(row.dark_land),F=F.tolist(),sky=Y.tolist(),sep=S.tolist(),aux=aux.tolist())
 audit=dict(index=k,utc=epoch,interval_s=length,angular_terms=len(F),interp_position_m=check[0]*1.e3,interp_sky_km=check[1],interp_sep_m=check[2]*1.e3,independent_bound_km=compare)
 return result,audit
def ch_error(coef,truth,g):
 est=(chebvander(g,len(coef)-1)@coef.reshape(len(coef),-1)).reshape(truth.shape)
 return float(abs(est-truth).max())
def evalpoly(c,z):
 return np.einsum('ti,i...->t...',chebvander(z,len(c)-1),c)
def sight(data,X,t):
 t=np.asarray(t,float)
 V=np.asarray(data['F']); stars=np.asarray(data['sky'])
 F=evalpoly(V,t/data['length'])
 F0=F[:,:,0]+mv(F[:,:,1:],X/RE)
 return F0
def separation(data,t,j):
 return evalpoly(np.asarray(data['sep'])[:,j],np.asarray(t)/data['length'])
def local(data,X,j=0):
 # Ray normal rotates by a negligible amount across an individual chord.
 N=len(X)
 def close(weight):
  def f(t):
   xy=sight(data,X,t)
   if weight!=0:xy+=weight*separation(data,t,j)
   return xy
  t=np.zeros(N)
  for _ in range(6):
   d=f(t);v=(f(t+.1)-f(t-.1))/.2
   t-=dot(d,v)/dot(v,v)
  vel=(f(t+.1)-f(t-.1))/.2
  normal=np.stack([-vel[:,1],vel[:,0]],axis=-1)/norm(vel)[:,None]
  return t,dot(f(t),normal),norm(vel),normal
 t,b,v,n=close(0.)
 R1,R2,mu=data['aux'][j]
 t1,b1,v1,_=close(-mu);t2,b2,v2,_=close(1.-mu)
 return dict(t=t,b=b,v=v,t1=t1,t2=t2,b1=b1,b2=b2,v1=v1,v2=v2,delay=t2-t1,cross=b2-b1,seq=2.*np.sqrt(np.maximum(0.,R2*R2-b2*b2))/v2,pri=2.*np.sqrt(np.maximum(0.,R1*R1-b1*b1))/v1)
def alts(data,t,lon,lat,X):
 f=evalpoly(np.asarray(data['sky']),np.asarray(t)/data['length'])
 U=up(lon,lat)
 st=unit(f[:,:3]);sol=unit(f[:,3:6]-X);moon=unit(f[:,6:]-X)
 return dict(star_alt=rad(dot(U,st)),sun_alt=rad(dot(U,sol)),moon_alt=rad(dot(U,moon)),moon_sep=np.arccos(np.clip(dot(st,moon),-1.,1.))/D2R,moon_lit=.5*(1-dot(sol,moon)))
def predict(data,lon,lat,h=0.,model=0):
 lon,lat,h=np.broadcast_arrays(np.atleast_1d(lon),np.atleast_1d(lat),np.atleast_1d(h))
 X=xyz(lon,lat,h)
 a=local(data,X,j=model)
 a.update(alts(data,a['t'],lon,lat,X))
 a.update(lon=lon,lat=lat,h=h,index=data['index'],utc=timeit(data['epoch'],a['t']),utc_primary=timeit(data['epoch'],a['t1']),utc_secondary=timeit(data['epoch'],a['t2']))
 return pd.DataFrame(a)
def verify(data):
 # Dense checks across all three geodetic curves.
 k=data['index'];z=traces(k)
 trial=z[z.dark].iloc[np.unique(np.rint(np.linspace(0,z.dark.sum()-1,35)).astype(int))]
 out=[]
 for lab,component in [('','b'),('pri_','b1'),('sec_','b2')]:
  trial0=trial[trial[lab+'lon'].notna()]
  d=predict(data,trial0[lab+'lon'].values,trial0[lab+'lat'].values)
  tn={'b':'t','b1':'t1','b2':'t2'}[component]
  dev=d[tn].to_numpy()-(Time(np.asarray(trial0.utc.tolist(),dtype='U26'),format='isot',scale='utc')-Time(data['epoch'],scale='utc')).sec
  out.append(dict(index=k,object=component,n=len(d),timing_max_s=max(abs(dev)),cross_max_km=abs(d[component]).max(),elevation_error=max(abs(d.star_alt.values-trial0.star_alt.values))))
  assert max(abs(dev))<.005 and abs(d[component]).max()<.03,(k,lab,out[-1])
 return out
@lru_cache(1)
def traces(k):
 return pd.read_csv(PATH/f'path_{k:03d}.csv.gz')
def stations():
 # MPC geocentric sine/cosine station coordinates are rounded.
 rows=[]
 for s in Path('raw/meta/ObsCodes.html').read_text().splitlines():
  try:l,rc,rs=(float(s[a:b].strip()) for a,b in ((4,13),(13,21),(21,30)))
  except ValueError:continue
  if not .97<np.hypot(rc,rs)<1.01:continue
  X=RE*np.array([rc*np.cos(l*D2R),rc*np.sin(l*D2R),rs])
  lo,la,a=erfa.gc2gd(1,X*1.e3)
  rows.append(dict(code=s[:3],label=s[30:].strip(),lon=lo/D2R,lat=la/D2R,alt=a))
 return pd.DataFrame(rows)
def near(data,obs):
 # Use one vectorized geocentric linearization before evaluating full expressions.
 X=xyz(obs.lon,obs.lat,obs.alt)
 pos=sight(data,X,np.zeros(len(obs)))
 vel=.5*(sight(data,X,np.ones(len(obs)))-sight(data,X,-np.ones(len(obs))))
 b=dot(np.stack([-vel[:,1],vel[:,0]],axis=-1),pos)/norm(vel)
 d=obs.loc[abs(b)<230.].reset_index(drop=True)
 if not len(d):return pd.DataFrame()
 p=predict(data,d.lon,d.lat,d.alt)
 p['code']=d.code;p['site']=d.label
 p=p[(abs(p.b)<100.)&(p.star_alt>=15)&(p.sun_alt< -6)]
 return p
def book():
 x=pd.read_csv(DEST/'opportunities.csv');obs=stations()
 print('MPC sites',len(obs),flush=True)
 library={'models':variants().index.tolist(),'events':[]};checks=[];accuracy=[];closest=[];ex=[]
 for i,row in x[x.dark].iterrows():
  data,audit=make(i,row)
  library['events'].append(data)
  accuracy.append(audit)
  checks.extend(verify(data))
  closest.append(near(data,obs))
  good='dark_land' if row.dark_land else 'dark'
  event=predict(data,row[good+'_lon'],row[good+'_lat'])
  ex.append(event)
  print(i,row.utc,round(audit['interp_position_m'],3),round(event.b.iat[0],4),flush=True)
 save(DEST/'station.json',json.dumps(library,allow_nan=False,separators=(',',':')).encode())
 for name,d in [('surrogate',pd.DataFrame(accuracy)),('line_checks',pd.DataFrame(checks)),('examples',pd.concat(ex)),('station_matches',pd.concat(closest))]:
  d.to_csv(DEST/(name+'.csv'),index=False)
def load():
 d=json.loads((DEST/'station.json').read_text())
 return {z['index']:z for z in d['events']}
if __name__=='__main__':
 if len(sys.argv)==1:book()
 else:
  k=int(sys.argv[1]);a,b=map(float,sys.argv[2:4]);h=float(sys.argv[4]) if len(sys.argv)>4 else 0.
  q=predict(load()[k],a,b,h)
  print('Conditional at longitude east, latitude north and ellipsoidal height. Seconds, km, km/s. Check altitudes.')
  print(q.T.to_string(header=False))
