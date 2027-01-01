import pyarrow.parquet as pq, pyarrow as pa, pyarrow.compute as pc, fsspec, sys, time, numpy as np, os
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
COL=['ID','GAIA','TWOMASS','ra','dec','RA_orig','Dec_orig','pmRA','pmDEC','plx','e_plx','Tmag','Jmag','Hmag','Kmag','GAIAmag','gaiabp','gaiarp','Teff','rad','mass','numcont','contratio','objType','disposition','w1mag']
def one(path):
  fs=fsspec.filesystem('s3',anon=True,default_block_size=2**20,default_cache_type='readahead')
  for a in range(4):
    try:
      out=[]
      pf=pq.ParquetFile(path,filesystem=fs,pre_buffer=True)
      for g in range(pf.metadata.num_row_groups):
        t=pf.read_row_group(g,['plx','Kmag','Tmag'])
        x=t['plx'].to_numpy(zero_copy_only=False).astype(float);k=t['Kmag'].to_numpy(zero_copy_only=False).astype(float);T=t['Tmag'].to_numpy(zero_copy_only=False).astype(float)
        with np.errstate(all='ignore'):
          mk=k+5*np.log10(x/100); m=(x>12.5)&(mk>6.2)&(mk<11.5)&(T<17)
        i=np.nonzero(m)[0]
        if len(i): out.append(pf.read_row_group(g,COL).take(pa.array(i)))
      return path,(pa.concat_tables(out) if out else None)
    except Exception as e: err=e; time.sleep(2*(a+1))
  return path,repr(err)
def batch(ps):
  with ThreadPoolExecutor(6) as e: return list(e.map(one,ps))
if __name__=='__main__':
  fs=fsspec.filesystem('s3',anon=True)
  ps=sorted(fs.glob('stpubdata/tess/public/hats/tic/tic/dataset/Norder=*/Dir=*/*.parquet'))
  print(len(ps),flush=True); t=time.time(); res=[];bad=[]
  B=[ps[i:i+12] for i in range(0,len(ps),12)]
  with ProcessPoolExecutor(6) as ex:
    for j,r in enumerate(ex.map(batch,B)):
      for p,x in r:
        if isinstance(x,str): bad.append((p,x))
        elif x is not None: res.append(x)
      if j%5==0: print(j,len(B),sum(len(x) for x in res),len(bad),round(time.time()-t),flush=True)
  pq.write_table(pa.concat_tables(res),'tic_mdwarfs.parquet'); print('done',bad[:3],len(bad),time.time()-t)
