"""TGLC light curves (TESS full-frame images, decontaminated with Gaia) -> searchable relative flux."""
import numpy as np,boto3,re,time
from botocore import UNSIGNED
from botocore.config import Config
from botocore.exceptions import ClientError
import wide,os
from wide import runmed,mad,ls,STEP
DT=np.dtype([('t','>f8'),('p','>f4'),('a','>f4'),('cp','>f4'),('ca','>f4'),('b','>f4'),('n','>i4'),('q','>i2'),('g','>i2')])
_s=None
def s3():
  global _s
  if _s is None: _s=boto3.client('s3',region_name='us-east-1',config=Config(signature_version=UNSIGNED,max_pool_connections=40,retries={'max_attempts':6,'mode':'standard'},read_timeout=60))
  return _s
def key(i,c):
  s,cam,ccd=c//100,c//10%10,c%10; p='%021d'%i
  return f'mast/hlsp/tglc/s{s:04d}/cam{cam}-ccd{ccd}/{p[:4]}/{p[4:8]}/{p[8:12]}/{p[12:16]}/hlsp_tglc_tess_ffi_gaiaid-{i}-s{s:04d}-cam{cam}-ccd{ccd}_tess_v1_llc.fits'
def get(i,c):
  try: b=s3().get_object(Bucket='stpubdata',Key=key(i,c))['Body'].read()
  except ClientError as e:
    if e.response['Error']['Code'] in('NoSuchKey','404'): return None
    raise
  o=0
  for h in range(2):   # two header units, the first without data
    while not any(b[o+j:o+j+8]==b'END     ' for j in range(0,2880,80)): o+=2880
    o+=2880
  n=int(re.search(rb'NAXIS2  = *(\d+)',b).group(1)); return np.frombuffer(b,DT,n,o),c
_b=None
def badset(c):
  global _b
  if _b is None: _b=np.load(os.path.dirname(os.path.abspath(__file__))+'/badtimes.npz')
  return _b[f'c{c}'] if f'c{c}' in _b.files else np.zeros(0,int)
def prep(d,F,win=1.0,inj=None,bad=True):
  d,code=d if isinstance(d,tuple) else (d,0)
  t=d['t'].astype('f8'); x=d['a'].astype('f8')/F; bk=d['b'].astype('f8')
  ok=np.isfinite(t)&np.isfinite(x)&(d['q']==0)&(d['g']==0)&np.isfinite(bk)
  if ok.sum()<200: return None
  t,x,bk=t[ok],x[ok],bk[ok]; dt=np.median(np.diff(t))
  db=bk-np.median(bk); ok=db<max(6*mad(bk),0.35*max(np.median(bk),60.))
  g=np.nonzero(np.diff(t)>0.25)[0]
  for i in g: ok&=~((t>t[i]-0.1)&(t<=t[i]))&~((t>=t[i+1])&(t<t[i+1]+0.15))
  ok&=(t>t[0]+0.15)&(t<t[-1]-0.1); t,x=t[ok],x[ok]
  if len(t)<150: return None
  if inj is not None: x=x+inj(t,dt)
  s=np.median(np.abs(np.diff(x)))*1.048
  if dt<STEP*0.7:
    b=np.floor(t/STEP).astype('i8'); u,iv,n=np.unique(b,return_inverse=True,return_counts=True)
    xb=np.bincount(iv,x)/n; o=x-xb[iv]>4*s       # drop single bright frames (flares)
    if o.any(): n=np.bincount(iv[~o],minlength=len(u)); xb=np.bincount(iv[~o],x[~o],minlength=len(u))/np.maximum(n,1)
    k=n>0; tb=(u[k]+0.5)*STEP if False else (np.bincount(iv,t)/np.bincount(iv))[k]; xb=xb[k]; eb=s/np.sqrt(n[k])
  else: tb,xb,eb=t,x,np.full(len(t),s)
  m=runmed(tb,xb,0.3); k=(xb-m)<4.5*np.maximum(eb,mad(xb-m)); tb,xb,eb=tb[k],xb[k],eb[k]
  if bad:
    k=~np.isin(np.floor(tb/STEP).astype(int),badset(code)); tb,xb,eb=tb[k],xb[k],eb[k]
    if len(tb)<80: return None
  rot=(0.,0.); T=tb[-1]-tb[0]
  if T>8 and len(tb)>200:
    y=xb-runmed(tb,xb,3.0); wy=1/eb**2; fr=np.arange(1/2.5,1/0.12,0.2/T); c=ls(tb,y,wy,fr); i=np.argmax(c)
    if c[i]>60:
      fb=fr[i]
      for it in range(3):
        ph=2*np.pi*tb*fb; A=np.column_stack([np.ones(len(tb))]+[q(k*ph) for k in range(1,3) for q in (np.sin,np.cos)]); z=(tb-tb.mean())/T; A=np.column_stack([A,A[:,1:5]*z[:,None]])
        k=np.ones(len(tb),bool)
        for _ in range(4):
          q_,*_r=np.linalg.lstsq(A[k]/eb[k,None],y[k]/eb[k],rcond=None); r=y-A@q_; k=np.abs(r)<3.5*max(mad(r),1e-9)
        xb=xb-A@q_; y=xb-runmed(tb,xb,3.0)
        rot=(1/fr[i],float(np.std(A@q_))) if it==0 else rot
        c=ls(tb,y,wy,fr); i2=np.argmax(c)
        if c[i2]<60: break
        fb=fr[i2]
  out=np.empty(len(tb)); seg=np.r_[0,np.nonzero(np.diff(tb)>0.25)[0]+1,len(tb)]
  for a,b in zip(seg[:-1],seg[1:]): out[a:b]=xb[a:b]-runmed(tb[a:b],xb[a:b],win) if b-a>10 else np.nan
  k=np.isfinite(out); return tb[k],out[k],eb[k],rot
