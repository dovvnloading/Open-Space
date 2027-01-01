import pyarrow.parquet as pq,pyarrow as pa,fsspec,time,numpy as np,sys
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
K=['parallax','parallax_over_error','phot_g_mean_mag','bp_rp','ecl_lat']
COL=['source_id','ra','dec','parallax','parallax_over_error','pmra','pmdec','phot_g_mean_mag','bp_rp','ruwe','ipd_frac_multi_peak','radial_velocity','radial_velocity_error','rv_nb_transits','rv_chisq_pvalue','non_single_star','ecl_lon','ecl_lat','b','phot_bp_rp_excess_factor','has_epoch_photometry','phot_variable_flag','has_epoch_rv']
def one(p):
  fs=fsspec.filesystem('s3',anon=True,default_block_size=2**20)
  for a in range(4):
    try:
      o=[];pf=pq.ParquetFile(p,filesystem=fs,pre_buffer=True)
      for g in range(pf.metadata.num_row_groups):
        t=pf.read_row_group(g,K); x,s,G,c,e=[t[k].to_numpy(zero_copy_only=False).astype(float) for k in K]
        with np.errstate(all='ignore'):
          T=G-0.00522555*c**3+0.0891337*c**2-0.633923*c+0.0324473; M=G+5*np.log10(x/100)
          m=(s>10)&(T<16)&(M>7.3)&(M<14)&(c>1.4)&(e>4)
        i=np.nonzero(m)[0]
        if len(i): o.append(pf.read_row_group(g,COL).take(pa.array(i)))
      return p,(pa.concat_tables(o) if o else None)
    except Exception as ex: err=ex; time.sleep(1+a)
  return p,repr(err)
def batch(ps):
  with ThreadPoolExecutor(8) as e: return list(e.map(one,ps))
if __name__=='__main__':
  from astropy_healpix import HEALPix; import astropy.units as u
  from astropy.coordinates import SkyCoord
  fs=fsspec.filesystem('s3',anon=True); ps=fs.glob('stpubdata/gaia/gaia_dr3/public/hats/gaia/dataset/Norder=*/Dir=*/*.parquet'); k=[]
  for p in ps:
    n=int(p.split('Norder=')[1].split('/')[0]); x=int(p.split('Npix=')[1].split('.')[0]); h=HEALPix(2**n,order='nested',frame='icrs')
    b=SkyCoord(h.healpix_to_skycoord([x])).barycentrictrueecliptic.lat.deg[0]
    if b>4-60/2**n: k.append(p)
  print(len(ps),len(k),flush=True); t=time.time(); B=[k[i::60] for i in range(60)]; R=[];bad=[]
  with ProcessPoolExecutor(5) as ex:
    for j,r in enumerate(ex.map(batch,B)):
      for p,x in r:
        if isinstance(x,str): bad.append((p,x))
        elif x is not None: R.append(x)
      if j%10==0: print(j,sum(map(len,R)),len(bad),round(time.time()-t),flush=True)
  pq.write_table(pa.concat_tables(R),'gnorth.parquet'); print('done',sum(map(len,R)),bad[:2],len(bad),round(time.time()-t))
