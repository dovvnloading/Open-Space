"""Second telescope: Zwicky Transient Facility DR23 light curves (1 arcsec pixels) folded on a TESS orbit.
python ztf.py signals.csv OUT.csv EXPOSURES.csv.gz [SHARD NSHARD]      needs columns gaia, ra, dec (2016), pmra, pmdec, P, t0 (BTJD), D (hours), depth
For every ZTF object within 10 arcsec: the mean dimming inside the dip, its error, and the largest of 60 other phases."""
import sys,time,numpy as np,pandas as pd,fsspec,pyarrow as pa,pyarrow.parquet as pq,astropy.units as u
from astropy_healpix import HEALPix
from astropy.coordinates import SkyCoord
from concurrent.futures import ThreadPoolExecutor
B='ipac-irsa-ztf/contributed/dr23/lc/hats/ztf_dr23_lc-hats/'; HP=HEALPix(2**13,order='nested',frame='icrs'); _p=None
def parts(fs):
  global _p
  if _p is None: _p={(int(l.split(',')[0]),int(l.split(',')[2])) for l in fs.cat(B+'partition_info.csv').decode().splitlines()[1:]}
  return _p
def near(ra,dec,rad=10):
  fs=fsspec.filesystem('s3',anon=True); ps=parts(fs); c=SkyCoord(ra*u.deg,dec*u.deg); F={}; o=[]
  for p in HP.cone_search_skycoord(c,rad*u.arcsec):
    for n in range(0,13):
      q=(n,int(p)>>(2*(13-n)))
      if q in ps: F.setdefault(q,[]).append((int(p)<<32,(int(p)+1)<<32)); break
  for (n,x),R in F.items():
    b=B+f'dataset/Norder={n}/Dir={x//10000*10000}/Npix={x}'
    for g0 in ([b+'.parquet'] if fs.exists(b+'.parquet') else fs.glob(b+'/*.parquet')):
      f=pq.ParquetFile(fs.open(g0,block_size=2**20))
      for g in range(f.metadata.num_row_groups):
        rg=f.metadata.row_group(g); st=next((rg.column(i).statistics for i in range(rg.num_columns) if rg.column(i).path_in_schema=='_healpix_29'),None)
        if st is None or any(a<=st.max and z>st.min for a,z in R): 
          t=f.read_row_group(g,columns=['_healpix_29','objectid','filterid','objra','objdec','lightcurve']); h=t['_healpix_29'].to_numpy(); m=np.zeros(len(h),bool)
          for a,z in R: m|=(h>=a)&(h<z)
          if m.any(): o.append(t.filter(pa.array(m)).to_pandas())
          del t
  if not o: return None
  d=pd.concat(o); d['sep']=SkyCoord(d.objra.values*u.deg,d.objdec.values*u.deg).separation(c).arcsec; return d[d.sep<rad].sort_values('sep')
def points(d,ra,dec):
  c=SkyCoord(ra*u.deg,dec*u.deg); o=[]
  for _,r in d.iterrows():
    l=r.lightcurve; l=pd.DataFrame({k:np.asarray(l[k]) for k in l}) if isinstance(l,dict) else pd.DataFrame(l); l=l[(l.catflags==0)&(l.magerr<.25)]
    if len(l)<15: continue
    m=l.mag.values; f=10**(-.4*(m-np.median(m))); s=np.maximum(1.4826*np.median(np.abs(f-1)),l.magerr.values*.92)
    t=l.hmjd.values+2400000.5-2457000+69.18/86400   # heliocentric, within 4 s of barycentric
    o.append(pd.DataFrame(dict(object=str(r.objectid),filter={1:'g',2:'r',3:'i'}[r.filterid],sep=round(r.sep,2),mag=np.median(m),btjd=t,flux=f,err=s)))
  return pd.concat(o,ignore_index=True) if o else None
def dim(x,P,t0,D):
  h=(x.btjd-t0)/P; h=(h-np.round(h))*P*24; i=(h.abs()<.35*D).values
  if not i.any(): return 0.,np.inf,0
  w=1/x.err.values**2; f=x.flux.values; k=np.zeros(len(x))
  for o,j in x.groupby('object').indices.items(): q=j[(h.values[j]<-.75*D)|(h.values[j]>.75*D)]; k[j]=np.average(np.clip(f[q],1-4*x.err.values[q],1+4*x.err.values[q]),weights=w[q]) if len(q) else 1.
  y=(k-f)[i]; w=w[i]; return float((y*w).sum()/w.sum()),float(w.sum()**-.5),int(i.sum())
def run(r):
  y=5.0; ra=r['ra']+r['pmra']*y/3.6e6/np.cos(np.radians(r['dec'])); dec=r['dec']+r['pmdec']*y/3.6e6; d=None
  for a in range(3):
    try: d=near(ra,dec); break
    except Exception as e: err=e; time.sleep(2)
  x=points(d,ra,dec) if d is not None and len(d) else None
  if x is None: return [dict(gaia=r['gaia'],P=r['P'],note='no ZTF data')],None
  o=[]; x['grp']=x.sep.lt(1.5).map({True:0,False:1})*np.ceil(x.sep/1.5)
  for (g,fl),z in list(x.groupby(['grp','filter']))+[((g,'all'),z) for g,z in x.groupby('grp')]:
    a,e,n=dim(z,r['P'],r['t0'],r['D']); q=[dim(z,r['P'],r['t0']+p*r['P'],r['D']) for p in np.linspace(.04,.96,60)]; s=[v[0]/v[1] for v in q if v[2]]
    o.append(dict(gaia=r['gaia'],P=r['P'],sep=round(z.sep.median(),1),filter=fl,mag=round(z.mag.median(),2),exposures=len(z),in_dip=n,dimming=a,err=e,sigma=a/e if n else 0.,other_max=max(s,default=0.),other_sd=float(np.std(s)) if s else 0.,expected=r['depth']))
  return o,x.drop(columns='grp').assign(gaia=r['gaia'])
if __name__=='__main__':
  d=pd.read_csv(sys.argv[1]); d=(d.iloc[int(sys.argv[4])::int(sys.argv[5])] if len(sys.argv)>5 else d).to_dict('records'); parts(fsspec.filesystem('s3',anon=True)); t=time.time()
  with ThreadPoolExecutor(3) as ex: R=list(ex.map(run,d))
  pd.DataFrame([a for o,_ in R for a in o]).to_csv(sys.argv[2],index=False,float_format='%.6g'); X=[x for _,x in R if x is not None]
  if X and len(sys.argv)>3: pd.concat(X).to_csv(sys.argv[3],index=False,float_format='%.6f')
  print(len(d),'signals',round(time.time()-t),'s')
