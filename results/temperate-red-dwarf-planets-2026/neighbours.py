"""TIC sources near a star, from the AWS copy.  neighbours(ra, dec, radius_arcsec) -> DataFrame"""
import numpy as np,pandas as pd,fsspec,pyarrow.parquet as pq,astropy.units as u
from astropy_healpix import HEALPix
from astropy.coordinates import SkyCoord
P='stpubdata/tess/public/hats/tic/tic/'; fs=fsspec.filesystem('s3',anon=True); _i=None
def parts():
  global _i
  if _i is None: _i={tuple(map(int,l.split(',')[:2])) for l in fs.cat(P+'partition_info.csv').decode().splitlines()[1:]}
  return _i
C=['ID','GAIA','ra','dec','pmRA','pmDEC','plx','Tmag','GAIAmag','Kmag','objType','disposition','_healpix_29']
def neighbours(ra,dec,rad=90.):
  c=SkyCoord(ra*u.deg,dec*u.deg); h=HEALPix(2**29,order='nested',frame='icrs'); k=HEALPix(2**11,order='nested',frame='icrs').cone_search_skycoord(c,rad*u.arcsec); o=[]
  F={}
  for p in k:
    for n in range(1,9):
      q=(n,int(p)>>(2*(11-n)))
      if q in parts(): F.setdefault(q,[]).append((int(p)<<36,(int(p)+1)<<36)); break
  for (n,x),R in F.items():
    f=pq.ParquetFile(fs.open(P+f'dataset/Norder={n}/Dir={x//10000*10000}/Npix={x}.parquet',block_size=2**20))
    j=f.schema_arrow.names.index('_healpix_29')
    for g in range(f.metadata.num_row_groups):
      st=f.metadata.row_group(g).column(j).statistics
      if any(a<=st.max and b>st.min for a,b in R): o.append(f.read_row_group(g,C).to_pandas())
  d=pd.concat(o); d['sep']=SkyCoord(d.ra.values*u.deg,d.dec.values*u.deg).separation(c).arcsec
  d['dE']=(d.ra-ra)*np.cos(np.radians(dec))*3600; d['dN']=(d.dec-dec)*3600
  return d[d.sep<rad].sort_values('sep').drop(columns='_healpix_29').reset_index(drop=True)
if __name__=='__main__':
  import sys; print(neighbours(float(sys.argv[1]),float(sys.argv[2])).to_string())
