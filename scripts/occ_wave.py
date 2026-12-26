"""Illustrative white-light diffraction for the separated projected disks.
Independent pupil-plane and observer-centred angular integrations test the kernel.
No observed occultation, no photometric noise model, and no instrument throughput.
"""
from occ_station import *
from scipy.special import j0, roots_legendre
from scipy.interpolate import CubicSpline
from scipy.ndimage import uniform_filter1d
from time import monotonic
FLOW=DEST/'wave';FLOW.mkdir(exist_ok=True)
def complex_limb(radius,L,bmax,step=.003):
 # L = wavelength times distance, in km^2. Fresnel diffraction integral over
 # an opaque circular disk after azimuthal reduction using the Bessel identity.
 # Interpolate the demodulated aperture transform, not a high-frequency carrier.
 n=int(np.ceil(1.35*np.pi*radius*(radius+bmax)/(2.*L)+48.))
 z,w=roots_legendre(n)
 r=radius*(z+1.)/2.
 weight=r*w*radius/2.*np.exp(1j*np.pi*r*r/L)*(2j*np.pi/L)
 bgrid=np.arange(0.,bmax+2*step,step)
 coef=np.column_stack([weight.real,weight.imag])
 values=[]
 for q in range(0,len(bgrid),512):
  vals=j0(bgrid[q:q+512,None]*(2.*np.pi/L*r[None,:]))@coef
  values.append(vals[:,0]+1j*vals[:,1])
 spline=CubicSpline(bgrid,np.concatenate(values))
 def eval_at(b):
  assert np.min(b)>=0 and np.max(b)<bmax
  return spline(b)*np.exp(1j*np.pi*b*b/L)
 return eval_at
def angle(radius,L,b):
 # Independent integral in polar coordinates centred on the line of sight.
 # Integrate out the radial coordinate, then transform the tangent endpoints.
 z,w=roots_legendre(2100)
 if b<radius:
  a=(z+1.)*np.pi/2.
  s=b*np.cos(a)+np.sqrt(radius**2-(b*np.sin(a))**2)
  return .5*w@np.exp(1j*np.pi*s*s/L)
 t=(z+1.)*np.pi/4.
 a=np.arcsin(radius*np.sin(t)/b)
 scale=radius*np.cos(t)/(b*np.cos(a))
 s=b*np.cos(a);u=radius*np.cos(t)
 return 1.-.25*w@(scale*(np.exp(1j*np.pi*(s-u)**2/L)-np.exp(1j*np.pi*(s+u)**2/L)))
def test():
 v=[]
 for radius in [3.04292828,.98213733]:
  for L in [.108,.17,.236]:
   fn=complex_limb(radius,L,17.)
   for offset in [0.,.02,.3,1.,0.71*radius,.99*radius,radius,1.01*radius,1.27*radius,2.*radius,12.32,16.9]:
    a=angle(radius,L,offset)
    b=1.+fn(np.array([offset]))[0]
    v.append(dict(R=radius,L=L,b=offset,independent=abs(a)**2,nominal=abs(b)**2,error=abs(a-b)))
 q=pd.DataFrame(v);q.to_csv(FLOW/'validation.csv',index=False)
 print('complex aperture error',q.error.max(),q.error.median(),'axial intensity',q[q.b==0].nominal.values,flush=True)
 assert q.error.max()<.0008 and np.max(abs(q[q.b==0].nominal-1.))<1.e-7
def stellar_grid(projected,nr,nt):
 z,w=roots_legendre(nr)
 a=(np.arange(nt)+.125)*2.*np.pi/nt
 p=projected*np.sqrt((z+1.)/2.)[:,None]*np.exp(1j*a[None,:])
 return np.r_[0.,p.ravel()],np.r_[0.,np.repeat(w*.5/nt,nt)]
def average(a,size):
 # Centered boxcar with exactly the stated integration time and trapezoidal ends.
 assert size%2==0
 y=uniform_filter1d(a,size,mode='nearest')
 return (y+np.roll(y,-1))/2.
def forecast(k,ns=31,nr=3,nt=16,step=.003,dt=.0005):
 assert k in [0,18]
 d=load()[k];star=pd.read_csv(DEST/'stellar_diameters.csv').set_index('idx').loc[k]
 D=AU*d['delta'];projected=.5*star.diam_mas*TMAS*D
 r1,r2,q=d['aux'][0]
 z,w=roots_legendre(ns);ll=600.+150.*z;w=w*.5
 source,area=stellar_grid(projected,nr,nt)
 obs=stations().set_index('code')
 # Rounded independent reference positions only. No permission to use a facility.
 codes=['J41','Y82'] if k==0 else ['361','D61']
 tgrid=np.arange(-int((.70 if k==0 else 1.3)/dt),int((1.26 if k==0 else 2.01)/dt)+1)*dt
 designs=[];br=[]
 for code in codes:
  u=obs.loc[code]
  x=xyz(u.lon,u.lat,u.alt)[None,:]
  m=local(d,x)
  t=tgrid+m['t1'][0]
  s=separation(d,t,0)
  assert norm(s).min()>r1+r2+.1
  base=sight(d,np.repeat(x,len(t),axis=0),t)
  p=base-q*s;h=base+(1.-q)*s
  b1=np.abs((p[:,0]+1j*p[:,1])[:,None]-source[None,:])
  b2=np.abs((h[:,0]+1j*h[:,1])[:,None]-source[None,:])
  b1max=b1.max();b2max=b2.max()
  designs.append((code,m,b1,b2))
  br.append([b1max,b2max])
 limit=np.max(br,axis=0)+.02
 out=np.zeros((len(designs),3,len(tgrid)))
 tic=monotonic()
 for i,(wl,weight) in enumerate(zip(ll,w)):
  L=wl*1.e-12*D
  primary=complex_limb(r1,L,limit[0],step)
  secondary=complex_limb(r2,L,limit[1],step)
  for j,(code,m,b1,b2) in enumerate(designs):
   u=1.+primary(b1);v=secondary(b2)
   both=abs(u+v)**2
   out[j,0]+=weight*(both@area)
   out[j,1]+=weight*both[:,0]
   out[j,2]+=weight*(abs(u)**2@area)
  if i%5==0:print('index',k,'wave',i,round(monotonic()-tic,2),flush=True)
 results=[];mm=[]
 for j,(code,m,b1,b2) in enumerate(designs):
  f=pd.DataFrame(dict(index=k,code=code,seconds=tgrid,geometric=((b1[:,0]>r1)&(b2[:,0]>r2)).astype(int),extended=out[j,0],point=out[j,1],single=out[j,2]))
  tpeak=m['delay'][0]
  for ms in [10,20,40,50,100,200,250]:
   width=int(round(ms*.001/dt))
   flux=average(f.extended.values,width)
   alone=average(f.single.values,width)
   f['ms'+str(ms)]=flux
   f['alone'+str(ms)]=alone
   dist=np.abs(tgrid-tpeak)
   sub=dist<max(.18,m['seq'][0]*.75)
   # Distinguish longest possible measured dip from guaranteed cadence. Evaluate
   # the deepest sampled drop at every possible camera start phase, no dead time.
   test=np.where(sub,alone-flux,-1.e30)
   best=np.array([np.max(test[p::width]) for p in range(width)])
   mm.append(dict(index=k,code=code,utc=timeit(d['epoch'],m['t2'][0]),g=d['g'],star_mas=star.diam_mas,star_km=2.*projected,fresnel_km=np.sqrt(.5*550.e-12*D),b1=m['b1'][0],b2=m['b2'][0],geom1=m['pri'][0],geom2=m['seq'][0],delay=tpeak,ms=ms,sec_flux_min=np.min(flux[sub]),point_min=np.min(average(f.point.values,width)[sub]),loss_minphase=min(best),loss_medphase=np.median(best),loss_maxphase=max(best),peak_rebound=flux[sub].max()))
  results.append(f)
 group='main' if ns==31 else 'refine'
 r=pd.concat(results);b=pd.DataFrame(mm)
 r.to_csv(FLOW/f'{k}_{group}.csv.gz',index=False,compression=dict(method='gzip',mtime=0))
 b.to_csv(FLOW/f'{k}_{group}_summary.csv',index=False)
 print(b[b.ms.isin([20,50,100])][['code','geom2','ms','loss_minphase','loss_medphase','loss_maxphase','peak_rebound']].round(3).to_string(index=False),flush=True)
def compare():
 rows=[]
 for k in [0,18]:
  raw=pd.read_csv(FLOW/f'{k}_main.csv.gz')
  fine=pd.read_csv(FLOW/f'{k}_refine.csv.gz')
  for code,x in raw.groupby('code'):
   y=fine[fine.code==code]
   for ms in [10,20,40,50,100,200,250]:
    col='ms'+str(ms)
    d=(x[col].to_numpy()-np.interp(x.seconds.values,y.seconds.values,y[col].values))
    keep=(x.seconds.values>x.seconds.min()+.13)&(x.seconds.values<x.seconds.max()-.13)
    rows.append(dict(index=k,code=code,ms=ms,max_error=abs(d[keep]).max(),rms=np.sqrt(np.mean(d[keep]**2))))
 y=pd.DataFrame(rows);y.to_csv(FLOW/'convergence.csv',index=False)
 print(y.groupby('ms')[['max_error','rms']].max().round(5))
if __name__=='__main__':
 if 'test' in sys.argv:test()
 if 'run' in sys.argv:
  for k in [0,18]:forecast(k)
 if 'refine' in sys.argv:
  for k in [0,18]:forecast(k,67,4,24,.002,.00025)
 if 'compare' in sys.argv:compare()
