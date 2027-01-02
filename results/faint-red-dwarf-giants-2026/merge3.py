"""Merge the third-selection shards.  python merge3.py INDIR OUTDIR"""
import sys,glob,pandas as pd
gz=dict(method='gzip',mtime=0)
for k,o,c in (('ztf','ztf.csv',None),('exp','ztf_exposures.csv.gz',gz),('fit','fits.csv',None),('fold','folded.csv.gz',gz)):
  x=pd.concat([pd.read_csv(f) for f in sorted(glob.glob(sys.argv[1]+f'/{k}-*'))],ignore_index=True); x=x.sort_values(['gaia'],kind='stable')
  if k=='exp': x=x[x.sep<8]; x['err']=x.err.round(4); x['flux']=x.flux.round(4); x['btjd']=x.btjd.round(5)
  x.to_csv(f'{sys.argv[2]}/{o}',index=False,compression=c); print(o,len(x))
