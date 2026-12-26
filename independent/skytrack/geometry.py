"""Occultation 121716. Distances in km, angular vectors in radians unless labeled.
t is elapsed SI seconds from 2026-12-27 06:30:18 UTC, near the event only.
"""
import csv
import datetime as dt
import json
from pathlib import Path
import erfa
import numpy as np
from numpy.linalg import norm
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
DATA = HERE/'data'
CTX = json.loads((DATA/'context.json').read_text())
MAP = CTX['map']
AU = 149597870.7
C = 299792.458
DAY = 86400.
R = 6378.137
F = 1/298.257223563
MAS = erfa.DAS2R/1000.
JD = 2461401.5
SOD = 23418.0
T0 = dt.datetime(2026,12,27,6,30,18,tzinfo=dt.timezone.utc)
GM = CTX['gm']
RAD = np.deg2rad
DEG = np.rad2deg
Z = np.zeros(3)
SHAPE = np.array([1.,1.,1./(1-F)])/R
H0 = np.array([MAP['x0'],MAP['y0']])*R
HV = np.array([MAP['xp'],MAP['yp']])*R/DAY
H_RATE = 6.300387486749/DAY
RADIUS = MAP['radius1']
def utc(t):
    return (T0+dt.timedelta(milliseconds=round(float(t)*1000))).isoformat(timespec='milliseconds').replace('+00:00','Z')

def jpltable(name):
    s=json.loads((DATA/name).read_text())['result'].split('$$SOE')[1].split('$$EOE')[0].strip()
    return [r for r in csv.reader(s.splitlines(),skipinitialspace=True)]

OBSROWS=[r for r in csv.reader(CTX['jpl_observer']['table'].splitlines(),skipinitialspace=True)]
GRID=CTX['de440s']
PV={k:CubicHermiteSpline(GRID['times'],np.array(v)[:,:3],np.array(v)[:,3:],extrapolate=False)
    for k,v in GRID['pv'].items()}
_ssb=jpltable('jpl_ssb.json')
assert all(f'06:{i:02}:00.' in r[1] for i,r in enumerate(_ssb))
_d=np.array([r[2:8] for r in _ssb],float)
BODY=CubicHermiteSpline(60*np.arange(len(_d))-1818.,_d[:,:3],_d[:,3:],extrapolate=False)
EOP=np.array([[float(r[i:j]) for i,j in ((18,27),(37,46),(58,68),(97,106),(116,125))]
              for r in CTX['iers']])
def unit(x): return x/norm(x)
def xyz(ra,dec): return erfa.s2c(RAD(ra),RAD(dec))
def radec(p):
    a,b=erfa.c2s(p)
    return np.array([DEG(a)%360, DEG(b)])
def basis(p):
    a,b=erfa.c2s(p)
    east=np.array([-np.sin(a),np.cos(a),0.])
    return np.array([east,np.cross(p,east)])
def normal(v): return unit(np.array([-v[1],v[0]]))
def delta(obj,star): return basis(star)@(obj-star)/MAS
def geod(r):
    lon,lat,h=erfa.gc2gd(1,r*1000.)
    return np.array([DEG(lon),DEG(lat),h])
def site(lon,lat,height_m=0.): return erfa.gd2gc(1,RAD(lon),RAD(lat),height_m)/1000.
def discriminant(b,u):
    a=(SHAPE*u)@(SHAPE*u)
    h=(SHAPE*b)@(SHAPE*u)
    k=(SHAPE*b)@(SHAPE*b)-1
    return h*h-a*k
def intersect(b,u):
    a=(SHAPE*u)@(SHAPE*u)
    h=(SHAPE*b)@(SHAPE*u)
    det=discriminant(b,u)
    if det < -1e-20: return None
    return b+u*((np.sqrt(max(det,0))-h)/a)
def published(t,offset_km=0.):
    p=xyz(MAP['lon0']-DEG(H_RATE*t),MAP['lat0'])
    xy=H0+t*HV+normal(HV)*offset_km
    return intersect(basis(p).T@xy,p)

def make_star(cat, observer, tcb, parallax=True, motion=True):
    q=xyz(cat['ra'],cat['dec'])
    # Gaia epoch propagation uses Julian years TCB and a Roemer term.
    years=((JD-2451545.)+tcb+observer@q/C/DAY)/365.25+2000-cat['ref_epoch']
    if not motion: years=0.
    mu=basis(q).T@np.array([cat['pmra'],cat['pmdec']])*MAS
    invdist=cat['parallax']*MAS/AU
    w=q*(1+invdist*cat['radial_velocity']*years*365.25*DAY)+mu*years
    return unit(w-invdist*observer if parallax else w)

def bend(srcdir, target, observer, deflector, mass_ratio):
    b=observer-deflector
    q=srcdir if target is None else unit(target-deflector)
    return erfa.ld(mass_ratio,srcdir,q,unit(b),norm(b)/AU,1.e-8)-srcdir

class Scene:
    """Compute sight lines at a common coordinate time near the occultation."""
    def __init__(self,t,dr='dr4',planets=True):
        self.t=t
        self.cat=CTX[dr] if isinstance(dr,str) else dr
        ut=(SOD+t)/DAY
        xp,yp,dut,dx,dy=EOP[0]*(1-ut)+EOP[1]*ut
        self.dut=dut
        self.tt=tt=ut+69.184/DAY
        self.tdb=tb=tt+erfa.dtdb(JD,tt,ut+dut/DAY,0.,0.,0.)/DAY
        self.tcb=erfa.tdbtcb(JD,tb)[1]
        self.sec=sec=tb*DAY-SOD
        ut1=ut+dut/DAY
        x,y,s=erfa.xys06a(JD,tt)
        self.cirs=erfa.c2ixys(x+dx*MAS,y+dy*MAS,s)
        self.era=erfa.era00(JD,ut1)
        self.gast=erfa.gst06a(JD,ut1,JD,tt)
        self.pn=erfa.pnm06a(JD,tt)
        pm=erfa.pom00(xp*erfa.DAS2R,yp*erfa.DAS2R,erfa.sp00(JD,tt))
        self.to_earth=erfa.c2tcio(self.cirs,self.era,pm)
        self.earth=PV['earth'](sec)
        self.ve=PV['earth'](sec,1)
        self.sun=PV['sun'](sec)
        self.planets=planets
        self.extra=[(PV[k](sec),GM[k]/GM['10']) for k in ('1','2','4','5','6','7','8','9')] if planets else []

    def lighttime(self,observer):
        delay=1043.
        for _ in range(4):
            target=BODY(self.sec-delay)
            rng=norm(target-observer)
            r=norm(observer-self.sun)+norm(target-self.sun)
            shapiro=2.*GM['10']/C**3*np.log((r+rng)/(r-rng))
            delay=rng/C+shapiro
        if not np.isfinite(delay): raise ValueError('Ephemeris valid only near occultation')
        return target,rng,delay

    def natural(self,p,observer,target=None):
        q=p+bend(p,target,observer,self.sun,1.)
        for pos,m in self.extra: q+=bend(p,target,observer,pos,m)
        return unit(q)

    def apparent(self,p,r=Z):
        vel=self.ve+np.cross(7.292115e-5*self.cirs[2],r)
        return erfa.ab(p,vel/C,norm(self.earth+r-self.sun)/AU,(1.-vel@vel/C**2)**0.5)

    def sight(self,r=Z):
        obs=self.earth+r
        target,rng,delay=self.lighttime(obs)
        ast=unit(target-obs)
        star=make_star(self.cat,obs,self.tcb)
        natstar=self.natural(star,obs)
        natast=self.natural(ast,obs,target)
        return ast,star,natast,natstar,rng,delay

    def plane(self,r=Z):
        _,_,a,s,d,_=self.sight(r)
        return basis(s)@(a-s)*d

    def residual(self,r_fixed):
        return self.plane(self.to_earth.T@r_fixed)

    def ray(self,shift_km=Z[:2]):
        # At z=0 and z=R solve natural angular equality iteratively in the
        # plane normal to the geocentric star. The resulting ray retains
        # site-dependent photon flight time and finite-source deflection.
        s=make_star(self.cat,self.earth,self.tcb)
        B=basis(s)
        xy=self.plane()+shift_km
        def tangent(z):
            p=xy.copy()
            for _ in range(3):
                r=B.T@p+z*s
                p+=self.plane(r)+shift_km
            return B.T@p+z*s
        r0=tangent(0.)
        r1=tangent(R)
        return self.to_earth@r0,self.to_earth@(r1-r0)/R

    def center(self,shift_km=Z[:2]):
        return intersect(*self.ray(shift_km))

    def circumstances(self,r_fixed):
        lon,lat,h=geod(r_fixed)
        up=xyz(lon,lat)
        r=self.to_earth.T@r_fixed
        obs=self.earth+r
        _,_,_,s,rng,_=self.sight(r)
        star=self.apparent(s,r)
        sun=self.apparent(unit(PV['sun'](self.sec-norm(obs-self.sun)/C)-obs),r)
        moon=PV['moon'](self.sec)
        moon=self.apparent(unit(PV['moon'](self.sec-norm(moon-obs)/C)-obs),r)
        alt=lambda p: DEG(np.arcsin(np.clip(up@(self.to_earth@p),-1.,1.)))
        return {'lon_deg':lon,'lat_deg':lat,'height_m':h,
                'star_alt_deg':alt(star),'sun_alt_deg':alt(sun),'moon_alt_deg':alt(moon),
                'moon_separation_deg':DEG(np.arccos(star@moon)),'range_km':rng}

V_ICRF = Scene(.5).plane()-Scene(-.5).plane()

def local_velocity(t,r_fixed,dr='dr4'):
    return (Scene(t+.25,dr).residual(r_fixed)-Scene(t-.25,dr).residual(r_fixed))/.5

def local_closest(r_fixed,dr='dr4',t_guess=None):
    def plane(t): return Scene(t,dr).residual(r_fixed)
    if t_guess is None: t_guess=minimize_scalar(lambda t:norm(plane(t)),bounds=(-325.,325.),method='bounded').x
    t=t_guess
    for _ in range(3):
        p=plane(t)
        v=local_velocity(t,r_fixed,dr)
        t-=np.dot(p,v)/np.dot(v,v)
    p=plane(t)
    v=local_velocity(t,r_fixed,dr)
    return t,p@normal(v),v

def radius_contacts(r_fixed,t,k,v,dr='dr4',radius=RADIUS):
    if abs(k)>radius: return None
    f=lambda a:norm(Scene(a,dr).residual(r_fixed))-radius
    w=1.2*radius/norm(v)
    return brentq(f,t-w,t),brentq(f,t,t+w)

def geo_closest(dr='dr4'):
    def pos(t):
        scene=Scene(t,dr)
        _,_,a,s,d,_=scene.sight()
        return basis(s)@(a-s)
    t=minimize_scalar(lambda t:norm(pos(t)),bounds=(-10.,10.),method='bounded',options={'xatol':1e-6}).x
    for _ in range(2):
        v=(pos(t+.5)-pos(t-.5))
        t-=pos(t)@v/(v@v)
    scene=Scene(t,dr)
    _,_,a,s,d,_=scene.sight()
    appa,apps=[scene.pn@scene.apparent(p) for p in (a,s)]
    xy=delta(appa,apps)
    return {'sec':t,'utc':utc(t),'separation_arcsec':norm(xy)/1000.,'pa_deg':DEG(np.arctan2(*xy)),
            'range_au':d/AU,'speed_km_s':norm(v)*d,'star_app_deg':radec(apps),'target_app_deg':radec(appa)}

def limb_times(dr='dr4'):
    f=lambda t:discriminant(*Scene(t,dr).ray())
    return brentq(f,-320.,-270.),brentq(f,270.,320.)
