"""Does a blended neighbour do the dimming?  ZTF DR23 light curves (1 arcsec pixels) folded on the TESS dips.
python ztf_neighbour.py TIC PERIOD T0_BTJD DURATION_H OUT.csv     (sky north of about -28 deg only)
Writes every clean exposure of every object within 8 arcsec: time, hours from mid-dip, relative flux, filter, separation."""
import sys,numpy as np,pandas as pd,fsspec,pyarrow.parquet as pq,astropy.units as u
from astropy_healpix import HEALPix
from astropy.coordinates import SkyCoord
P='ipac-irsa-ztf/contributed/dr23/lc/hats/ztf_dr23_lc-hats/'
def near(ra,dec,rad=8):
  fs=fsspec.filesystem('s3',anon=True); parts={(int(l.split(',')[0]),int(l.split(',')[2])) for l in fs.cat(P+'partition_info.csv').decode().splitlines()[1:]}
  c=SkyCoord(ra*u.deg,dec*u.deg); F={}; o=[]
  for p in HEALPix(2**13,order='nested',frame='icrs').cone_search_skycoord(c,rad*u.arcsec):
    for n in range(0,11):
      q=(n,int(p)>>(2*(13-n)))
      if q in parts: F.setdefault(q,[]).append((int(p)<<32,(int(p)+1)<<32)); break
  for (n,x),R in F.items():
    b=P+f'dataset/Norder={n}/Dir={x//10000*10000}/Npix={x}'
    for g0 in ([b+'.parquet'] if fs.exists(b+'.parquet') else fs.glob(b+'/*.parquet')):
      f=pq.ParquetFile(fs.open(g0,block_size=2**20))
      for g in range(f.metadata.num_row_groups):
        rg=f.metadata.row_group(g); st=next((rg.column(i).statistics for i in range(rg.num_columns) if rg.column(i).path_in_schema=='_healpix_29'),None)
        if st is None or any(a<=st.max and z>st.min for a,z in R): o.append(f.read_row_group(g).to_pandas())
  d=pd.concat(o); d['sep']=SkyCoord(d.objra.values*u.deg,d.objdec.values*u.deg).separation(c).arcsec; return d[d.sep<rad].sort_values('sep')
def points(d,per,t0):
  o=[]
  for _,r in d.iterrows():
    l=r.lightcurve; l=pd.DataFrame({k:np.asarray(l[k]) for k in l}) if isinstance(l,dict) else pd.DataFrame(l); l=l[(l.catflags==0)&(l.magerr<.1)]
    if len(l)<15: continue
    m=l.mag.values; f=10**(-.4*(m-np.median(m))); s=1.4826*np.median(np.abs(f-1)); t=l.hmjd.values+2400000.5-2457000+69.18/86400; h=(t-t0)/per; h=(h-np.round(h))*per*24
    o.append(pd.DataFrame(dict(object=str(r.objectid),filter={1:'g',2:'r',3:'i'}[r.filterid],sep_arcsec=round(r.sep,2),median_mag=np.median(m),btjd=t,hours=h,flux=f,err=s)))
  return pd.concat(o)
def dimming(x,D):
  i=x.hours.abs()<.4*D
  if not i.any(): return 0.,np.inf,0
  o=x[x.hours.abs()>.75*D].groupby('object').flux.mean(); y=1-x.flux[i]/x.object[i].map(o); w=1/x.err[i]**2; return float((y*w).sum()/w.sum()),float(w.sum()**-.5),int(i.sum())
if __name__=='__main__':
  import os; i,per,t0,D=int(sys.argv[1]),*map(float,sys.argv[2:5]); r=pd.read_csv(os.path.dirname(os.path.abspath(__file__))+'/targets.csv.gz').set_index('ID').loc[i]; y=20.5
  x=points(near(r.ra+r.pmRA*y/3.6e6/np.cos(np.radians(r.dec)),r.dec+r.pmDEC*y/3.6e6),per,t0); x.to_csv(sys.argv[5],index=False,float_format='%.6f')
  for k,g in x.groupby(x.sep_arcsec.round()): a,e,n=dimming(g,D); z=[dimming(g.assign(hours=((g.btjd-t0)/per-p-np.round((g.btjd-t0)/per-p))*per*24),D) for p in np.arange(.02,.99,.02)]; print(f'{k:.0f} arcsec: {len(g)} exposures, {n} in the dip, dimming {1e3*a:.1f} +- {1e3*e:.1f} ppt; largest at 48 other phases {max(q[0]/q[1] for q in z if q[2]):.1f} sigma')
