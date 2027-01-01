# per sector/cam/ccd: time, quality, mid WCS, barycentric correction, cube geometry -> npz
import boto3,io,os,sys,numpy as np,warnings,json,time
from astropy.io import fits
from botocore import UNSIGNED
from botocore.config import Config
from concurrent.futures import ProcessPoolExecutor
warnings.filterwarnings('ignore')
HZ=os.environ.get('HZ','.');B='stpubdata';O=HZ+'/tails';os.makedirs(O,exist_ok=True)
def go(a):
  s,cam,ccd=a; o=f'{O}/s{s:04d}-{cam}-{ccd}.npz'
  if os.path.exists(o): return 1
  c=boto3.client('s3',region_name='us-east-1',config=Config(signature_version=UNSIGNED,retries={'max_attempts':6}))
  k=f'tess/public/mast/tess-s{s:04d}-{cam}-{ccd}-cube.fits'
  try: n=c.head_object(Bucket=B,Key=k)['ContentLength']
  except Exception as e: return f'{k} {e}'
  rng=lambda a,b:c.get_object(Bucket=B,Key=k,Range=f'bytes={a}-{b}')['Body'].read()
  h=rng(2880,2880*12-1); hd=fits.Header.fromstring(h.decode('latin1').split('END'+' '*77)[0]+'END'+' '*77)
  i=0; blk=h
  p=0
  while b'END'+b' '*77 not in h[p:p+2880]: p+=2880
  off=2880+p+2880
  dims=[hd[f'NAXIS{i}'] for i in (1,2,3,4)]; size=4*int(np.prod(dims,dtype=np.int64)); t0=off+size+(-size)%2880
  raw=rng(0,off-1)[:2880]  # primary
  tail=rng(t0,n-1); prim=fits.PrimaryHDU(); b=io.BytesIO(); prim.writeto(b); f=fits.open(io.BytesIO(b.getvalue()+tail),ignore_missing_end=True)
  T=f[1].data; nm=T.names
  q=T['DQUALITY'] if 'DQUALITY' in nm else np.zeros(len(T),int)
  good=np.nonzero((np.asarray(T['CRVAL1'],float)!=0)&np.isfinite(np.asarray(T['CRVAL1'],float))&(np.asarray(T['CD1_1'],float)!=0)&(q==0))[0]
  w={}
  if len(good):
    m=good[len(good)//2]
    for x in nm:
      if x in('RADESYS','EQUINOX','WCSAXES','CTYPE1','CTYPE2','CRVAL1','CRVAL2','CRPIX1','CRPIX2','CD1_1','CD1_2','CD2_1','CD2_2') or (x[:2] in('A_','B_') and 'MAX' not in x) or x[:3] in('AP_','BP_'):
        v=T[x][m]; w[x]=v if isinstance(v,str) else (int(v) if 'ORDER' in x or x=='WCSAXES' else float(v))
  np.savez_compressed(o,tstart=np.asarray(T['TSTART'],float),tstop=np.asarray(T['TSTOP'],float),bary=np.asarray(T['BARYCORR'],float),q=np.asarray(q),exp=np.asarray(T['EXPOSURE'],float),wcs=json.dumps(w),off=off,dims=dims,cr1=np.asarray(T['CRVAL1'],float),cr2=np.asarray(T['CRVAL2'],float),size=n)
  return 1
if __name__=='__main__':
  t=time.time(); J=[(s,a,b) for s in range(1,112) for a in range(1,5) for b in range(1,5)]
  with ProcessPoolExecutor(8) as e: R=list(e.map(go,J,chunksize=4))
  print(time.time()-t,sum(r==1 for r in R),[r for r in R if r!=1][:5])
