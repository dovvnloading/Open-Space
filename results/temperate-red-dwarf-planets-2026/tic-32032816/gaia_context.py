"""Is TIC 32032816 an ordinary single star in Gaia DR3?  Compares it with every similar star in 24 sky partitions of the AWS copy.
python gaia_context.py  -> gaia_context.csv (the sample), gaia_context.json (the star's rank in it)"""
import json,numpy as np,pandas as pd,fsspec,pyarrow.parquet as pq
from concurrent.futures import ThreadPoolExecutor
P='stpubdata/gaia/gaia_dr3/public/hats/gaia/'; fs=fsspec.filesystem('s3',anon=True); ME=4667742458402398208
C=['source_id','parallax','parallax_error','phot_g_mean_mag','bp_rp','ruwe','astrometric_excess_noise','astrometric_excess_noise_sig','ipd_frac_multi_peak','ipd_gof_harmonic_amplitude','phot_bp_rp_excess_factor','radial_velocity_error','rv_nb_transits','grvs_mag','non_single_star','visibility_periods_used']
L=[tuple(map(int,l.split(',')[:2])) for l in fs.cat(P+'partition_info.csv').decode().splitlines()[1:]]
def get(q):
  n,x=q; f=pq.ParquetFile(fs.open(P+f'dataset/Norder={n}/Dir={x//10000*10000}/Npix={x}.parquet',block_size=2**22)); c=[k for k in C if k in f.schema_arrow.names]; d=f.read(c,use_threads=False).to_pandas(); return d[(d.parallax>10)&d.phot_g_mean_mag.between(14.5,15.5)&d.bp_rp.between(2.55,2.95)&(d.parallax/d.parallax_error>50)]
me=2333871233381754576; mine=next(q for q in L if q[1]==me>>(2*(29-q[0]))); rng=np.random.default_rng(3); pick=[mine]+[L[i] for i in rng.choice(len(L),23,replace=False) if L[i]!=mine]
with ThreadPoolExecutor(6) as ex: D=pd.concat(ex.map(get,pick))
D['MG']=D.phot_g_mean_mag+5*np.log10(D.parallax/100); D['rv_scatter']=D.radial_velocity_error*np.sqrt(2*D.rv_nb_transits/np.pi)   # DR3 error of the median -> scatter of single visits
p=np.polyfit(D.bp_rp,D.MG,2)
for _ in range(5): r=D.MG-np.polyval(p,D.bp_rp); k=(r-r.median()).abs()<.4; p=np.polyfit(D.bp_rp[k],D.MG[k],2)
D['dMG']=D.MG-np.polyval(p,D.bp_rp); D.to_csv('gaia_context.csv',index=False,float_format='%.6g'); s=D[D.source_id==ME].iloc[0]; o=dict(sample=len(D))
for c in('ruwe','astrometric_excess_noise','astrometric_excess_noise_sig','ipd_frac_multi_peak','ipd_gof_harmonic_amplitude','phot_bp_rp_excess_factor','dMG'): o[c]=dict(value=float(s[c]),percentile=float(100*(D[c]<s[c]).mean()),median=float(D[c].median()))
g=D[(D.grvs_mag-s.grvs_mag).abs()<.15]; o['rv_scatter_kms']=dict(value=float(s.rv_scatter),percentile=float(100*(g.rv_scatter.dropna()<s.rv_scatter).mean()),median=float(g.rv_scatter.median()),n=int(g.rv_scatter.notna().sum()),visits=int(s.rv_nb_transits))
o['binary_sequence_dMG']=-2.5*np.log10(2); o['main_sequence_scatter']=float(1.4826*(D.dMG-D.dMG.median()).abs().median()); json.dump(o,open('gaia_context.json','w'),indent=1); print(json.dumps(o,indent=1))
