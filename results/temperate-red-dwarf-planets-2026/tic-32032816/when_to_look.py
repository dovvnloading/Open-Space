"""Dips of TIC 32032816 that can be watched whole from three southern sites.  python when_to_look.py -> when_to_look.csv
Whole dip plus 45 minutes each side, Sun below -15 deg, star above 35 deg.  Times are UTC at the observatory."""
import numpy as np,pandas as pd,astropy.units as u,os
from astropy.time import Time; from astropy.coordinates import SkyCoord,EarthLocation,AltAz,get_sun
from astropy.utils import iers; iers.conf.auto_download=False; iers.conf.iers_degraded_accuracy='warn'
H=os.path.dirname(os.path.abspath(__file__))+'/'; f=pd.read_csv(H+'../fits.csv'); f=f[f.TIC==32032816].iloc[0]; c=SkyCoord(56.25437*u.deg,-68.04993*u.deg)
S={'Cerro Tololo, Chile':(-70.806,-30.169,2200),'Sutherland, South Africa':(20.810,-32.380,1800),'Siding Spring, Australia':(149.071,-31.273,1150)}; n=np.arange(np.ceil((Time('2027-01-02').jd-2457000-f.t0)/f.P),np.floor((Time('2028-01-01').jd-2457000-f.t0)/f.P)+1); o=[]
for nm,(a,b,h) in S.items():
  L=EarthLocation.from_geodetic(a*u.deg,b*u.deg,h*u.m); tb=Time(f.t0+n*f.P+2457000,format='jd',scale='tdb',location=L); t=Time((tb-tb.light_travel_time(c)).utc.jd,format='jd',scale='utc')
  w=(f.T14_h/2+.75)/24; ok=np.ones(len(n),bool)
  for x in(-w,-w/2,0,w/2,w): q=t+x*u.day; A=AltAz(obstime=q,location=L); ok&=(c.transform_to(A).alt.deg>35)&(get_sun(q).transform_to(A).alt.deg<-15)
  for i in np.nonzero(ok)[0]: o.append(dict(site=nm,mid_dip_utc=t[i].iso[:16],uncertainty_min=round(float(1440*np.hypot(max(f.t0_hi,f.t0_lo),n[i]*max(f.P_hi,f.P_lo))),1),altitude_deg=round(float(c.transform_to(AltAz(obstime=t[i],location=L)).alt.deg))))
d=pd.DataFrame(o).sort_values('mid_dip_utc'); d.to_csv(H+'when_to_look.csv',index=False); print(len(d)); print(d.to_string())
