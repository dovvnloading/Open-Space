"""TESS Input Catalog rows and Gaia DR3 neighbours for a list of positions.  python tic.py signals.csv OUT.csv NEIGHBOURS.csv"""
import sys,numpy as np,pandas as pd,fsspec,pyarrow.parquet as pq,astropy.units as u
from astropy_healpix import HEALPix
from astropy.coordinates import SkyCoord
from concurrent.futures import ThreadPoolExecutor
HP=HEALPix(2**11,order='nested',frame='icrs')
CATS=dict(tic=('stpubdata/tess/public/hats/tic/tic/',['ID','GAIA','ra','dec','Tmag','Jmag','Hmag','Kmag','e_Kmag','w1mag','TWOMASS']),gaia=('stpubdata/gaia/gaia_dr3/public/hats/gaia/',['source_id','ra','dec','parallax','parallax_error','phot_g_mean_mag','bp_rp','ruwe','pmra','pmdec','radial_velocity_error','phot_variable_flag']))
_p={}
def near(cat,ra,dec,rad):
  B,C=CATS[cat]; fs=fsspec.filesystem('s3',anon=True)
  if cat not in _p:
    l=fs.cat(B+'partition_info.csv').decode().splitlines(); h=l[0].split(','); a,b=h.index('Norder'),h.index('Npix'); _p[cat]={(int(float(x.split(',')[a])),int(float(x.split(',')[b]))) for x in l[1:]}
  c=SkyCoord(ra*u.deg,dec*u.deg); F={}; o=[]
  for p in HP.cone_search_skycoord(c,rad*u.arcsec):
    for n in range(0,12):
      q=(n,int(p)>>(2*(11-n)))
      if q in _p[cat]: F.setdefault(q,[]).append((int(p)<<36,(int(p)+1)<<36)); break
  for (n,x),R in F.items():
    b=B+f'dataset/Norder={n}/Dir={x//10000*10000}/Npix={x}'
    for g0 in ([b+'.parquet'] if fs.exists(b+'.parquet') else fs.glob(b+'/*.parquet')):
      f=pq.ParquetFile(fs.open(g0,block_size=2**20))
      for g in range(f.metadata.num_row_groups):
        rg=f.metadata.row_group(g); st=next((rg.column(i).statistics for i in range(rg.num_columns) if rg.column(i).path_in_schema=='_healpix_29'),None)
        if st is None or any(a<=st.max and z>st.min for a,z in R):
          t=f.read_row_group(g,columns=C+['_healpix_29']); h=t['_healpix_29'].to_numpy(); m=np.zeros(len(h),bool)
          for a,z in R: m|=(h>=a)&(h<z)
          if m.any(): o.append(t.filter(m).to_pandas())
  if not o: return pd.DataFrame(columns=C+['sep'])
  d=pd.concat(o); d['ra']=pd.to_numeric(d.ra); d['dec']=pd.to_numeric(d.dec); k=SkyCoord(d.ra.values*u.deg,d.dec.values*u.deg); d['sep']=k.separation(c).arcsec; d['pa']=c.position_angle(k).deg; return d[d.sep<rad].sort_values('sep').drop(columns='_healpix_29')
def one(r):
  for a in range(3):
    try:
      t=near('tic',r['ra'],r['dec'],4); g=near('gaia',r['ra'],r['dec'],63); break
    except Exception as e: err=e
  else: raise err
  m=t[t.GAIA.astype(str).str.split('.').str[0]==str(r['gaia'])]; m=m if len(m) else t; b=m.iloc[0] if len(m) else {}
  return dict(gaia=r['gaia'],**{k:b.get(k) for k in ('ID','Tmag','Jmag','Hmag','Kmag','e_Kmag','TWOMASS')}),g.assign(target=r['gaia'])
if __name__=='__main__':
  d=pd.read_csv(sys.argv[1]).drop_duplicates('gaia').to_dict('records'); near('tic',d[0]['ra'],d[0]['dec'],1); near('gaia',d[0]['ra'],d[0]['dec'],1)
  with ThreadPoolExecutor(12) as ex: R=list(ex.map(one,d))
  pd.DataFrame([a for a,_ in R]).to_csv(sys.argv[2],index=False); pd.concat([b for _,b in R]).to_csv(sys.argv[3],index=False); print(len(R))
