"""The same dips in NASA's own 2-minute light curves (different cadence, apertures and corrections).
python spoc_check.py in.csv out.csv   (columns ID,P,t0,D)
For each star and each of PDCSAP (corrected) and SAP (raw) flux: significance at the fixed orbit, and at every other phase."""
import sys,io,numpy as np,pandas as pd,boto3,srch,vet
from astropy.io import fits
from botocore import UNSIGNED
from botocore.config import Config
from concurrent.futures import ThreadPoolExecutor
S3=boto3.client('s3',config=Config(signature_version=UNSIGNED,max_pool_connections=20),region_name='us-east-1')
def keys(i):
  z=f'{int(i):016d}'; P=[p['Prefix'] for p in S3.list_objects_v2(Bucket='stpubdata',Prefix='tess/public/tid/',Delimiter='/')['CommonPrefixes']]
  f=lambda p:[o['Key'] for o in S3.list_objects_v2(Bucket='stpubdata',Prefix=f'{p}{z[:4]}/{z[4:8]}/{z[8:12]}/{z[12:]}/').get('Contents',[]) if o['Key'].endswith('s_lc.fits')]
  with ThreadPoolExecutor(20) as ex: return sum(ex.map(f,P),[])
def read(k):
  h=fits.open(io.BytesIO(S3.get_object(Bucket='stpubdata',Key=k)['Body'].read())); d=h[1].data; crowd=h[1].header.get('CROWDSAP',np.nan); q=(d['QUALITY']&0b1010111111)==0
  return {c:np.asarray(d[c],'f8') for c in('TIME','PDCSAP_FLUX','SAP_FLUX','SAP_BKG')},q,crowd,h[0].header['SECTOR']
def run(x):
  L=[read(k) for k in keys(x.ID)]; o=dict(ID=int(x.ID),P=x.P,sectors=' '.join(str(l[3]) for l in sorted(L,key=lambda l:l[3])),crowdsap=np.mean([l[2] for l in L]) if L else np.nan)
  for c in('PDCSAP_FLUX','SAP_FLUX'):
    Q=[]
    for d,q,cr,s in sorted(L,key=lambda l:l[3]):
      g=q&np.isfinite(d[c])&np.isfinite(d['TIME']); t=d['TIME'][g]; f=d[c][g]
      if len(t)<500: continue
      m=np.median(f); z=np.zeros(len(t)); p=srch.prep(t,f/m,np.abs(d['SAP_BKG'][g])/m*1e-9+1+0*z+1e-6*np.sin(np.arange(len(t))),1+1e-6*np.sin(np.arange(len(t))),z+1e-6*np.sin(np.arange(len(t))),z+1e-6*np.cos(np.arange(len(t))),1.)
      if p: Q.append(p)
    if not Q: continue
    S=srch.ses(Q,x.D/24); E=srch.evaluate(Q,x.P,x.t0,x.D/24,S); ph=np.arange(0,1,x.D/24/x.P/2); M=np.array([srch.mes(srch.evaluate(Q,x.P,x.t0+a*x.P,x.D/24,S)) for a in ph]); k=np.minimum(ph,1-ph)*x.P>1.2*x.D/24; u=c.split('_')[0].lower()
    o.update({u+'_n':len(E),u+'_sigma':srch.mes(E),u+'_depth_ppm':vet.dep(E)*1e6,u+'_err_ppm':vet.err(E)*1e6,u+'_other_max':M[k].max(),u+'_other_std':M[k].std()})
  return o
if __name__=='__main__': x=pd.DataFrame([run(r) for r in pd.read_csv(sys.argv[1]).itertuples()]); x.to_csv(sys.argv[2],index=False,float_format='%.7g'); print(x.T.to_string())
