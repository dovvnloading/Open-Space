"""Forced difference photometry of one star from raw TESS FFI cubes (stpubdata)."""
import numpy as np, json, glob, os, boto3, warnings, time
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from botocore import UNSIGNED
from botocore.config import Config
from concurrent.futures import ThreadPoolExecutor
from scipy.special import erf
warnings.filterwarnings('ignore')
HZ=os.environ.get('HZ','.'); R=4; SIG=0.80       # cutout half-size (px), PRF core width (px)
_s3=None
def s3():
  global _s3
  if _s3 is None: _s3=boto3.client('s3',region_name='us-east-1',config=Config(signature_version=UNSIGNED,max_pool_connections=40,retries={'max_attempts':8,'mode':'adaptive'},read_timeout=60))
  return _s3
class Geo:
  def __init__(s):
    s.g=[]; cen=[]
    for f in sorted(glob.glob(HZ+'/tails/*.npz')):
      z=np.load(f); w=json.loads(str(z['wcs']))
      if not w: continue
      h=fits.Header()
      for k,v in w.items():
        if isinstance(v,str) or np.isfinite(v): h[k]=v
      h['NAXIS']=2;h['NAXIS1']=2136;h['NAXIS2']=2078
      try: W=WCS(h)
      except Exception: continue
      ra,de=W.all_pix2world([1068.],[1024.],0); cen.append((ra[0],de[0])); s.g.append((os.path.basename(f)[:-4],W,f))
    a=np.radians(np.array(cen)); s.v=np.c_[np.cos(a[:,1])*np.cos(a[:,0]),np.cos(a[:,1])*np.sin(a[:,0]),np.sin(a[:,1])]
  def find(s,ra,de,pmra=0,pmde=0,ep0=2000.,edge=R+1):
    a,d=np.radians(ra),np.radians(de); u=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
    out=[]
    for i in np.nonzero(s.v@u>np.cos(np.radians(9.5)))[0]:
      n,W,f=s.g[i]; sec=int(n[1:5]); yr=2018.58+(sec-1)*27.0/365.25
      d1=de+pmde*(yr-ep0)/3.6e6; r1=ra+pmra*(yr-ep0)/3.6e6/np.cos(np.radians(de))
      try: x,y=W.all_world2pix([r1],[d1],0,quiet=True)
      except Exception: continue
      x,y=x[0],y[0]
      if 44+edge<=x<=2091-edge and edge<=y<=2047-edge: out.append((n,f,float(x),float(y)))
    return out
def prf(dx,dy,sig=SIG):
  # pixel-integrated: 85% core gaussian + 15% wide gaussian
  def g(s): 
    e=lambda z:0.5*(erf((z+.5)/(s*2**.5))-erf((z-.5)/(s*2**.5)))
    return e(dx)*e(dy)
  return 0.8*g(sig)+0.2*g(1.9*sig)
_eph=(Time(2458300+np.arange(0,3300,1.),format='jd',scale='tdb'))
_xyz=None
def bary(t,ra,de):
  """light-travel correction (d) from geocentre-level position; TESS orbit (<1.3 s) ignored. t in BTJD"""
  global _xyz
  if _xyz is None: _xyz=np.array(get_body_barycentric('earth',_eph,ephemeris='builtin').xyz.to_value('AU'))
  a,d=np.radians(ra),np.radians(de); u=np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
  return np.interp(t+2457000,_eph.jd,u@_xyz)*499.00478/86400
def cut(name,f,x,y,r=R):
  z=np.load(f); off=int(z['off']); d=[int(v) for v in z['dims']]; nt,nc,nr=d[1],d[2],d[3]
  x0,y0=int(round(x))-r,int(round(y))-r; w=2*r+1; k=f'tess/public/mast/tess-{name}-cube.fits'
  def row(j):
    a=off+4*2*nt*(nc*(y0+j)+x0); b=a+4*2*nt*w-1
    for q in range(5):
      try: return np.frombuffer(s3().get_object(Bucket='stpubdata',Key=k,Range=f'bytes={a}-{b}')['Body'].read(),'>f4').reshape(w,nt,2)[:,:,0].astype('f4')
      except Exception as e: err=e; time.sleep(1+q)
    raise err
  return z,x0,y0,row
def reduce_cut(C,x,y,x0,y0,z,ra,de):
  """C: (rows,cols,time). Returns t(BJD-2457000), dflux e/s (PRF fit), bkg, chi"""
  w=C.shape[0]; yy,xx=np.mgrid[0:w,0:w]; P=prf(xx+x0-x,yy+y0-y)
  t=0.5*(z['tstart']+z['tstop']); D=C.reshape(w*w,-1).T.astype('f8'); q=z['q']
  ok=(q==0)&np.isfinite(D).all(1)&np.isfinite(t)&(D.sum(1)!=0)&(t>1000)
  if ok.sum()<200: return None
  t,D=t[ok],D[ok]
  med=np.median(D,0); S=med.reshape(w,w)
  gy,gx=np.gradient(S)
  gp=lambda a:a.ravel()
  rr=np.hypot(xx+x0-x,yy+y0-y).ravel()
  A=np.c_[P.ravel(),np.ones(w*w),(xx-w//2).ravel()/w,(yy-w//2).ravel()/w]
  J=np.c_[gp(gx),gp(gy)]; J=J/np.maximum(np.abs(J).max(0),1e-9)
  A=np.c_[A,J]
  # weights: photon noise of the median scene + floor
  raw=np.maximum(med-np.percentile(med,10),0)+np.maximum(np.percentile(med,10),0)+60.
  W=1/np.sqrt(raw); Q=np.linalg.pinv(A*W[:,None])
  X=D-med; coef=(X*W)@Q.T
  res=(X-coef@A.T)*W; chi=np.sqrt((res[:,rr<2.5]**2).mean(1))
  # aperture check flux: 3x3 minus border median
  ap=(rr<1.6); bd=(np.abs(xx-w//2).ravel()==w//2)|(np.abs(yy-w//2).ravel()==w//2)
  fap=X[:,ap].sum(1)-np.median(X[:,bd],1)*ap.sum()
  bk=np.median(D[:,bd],1)
  return dict(t=t+bary(t,ra,de)+0*t,f=coef[:,0].astype('f4'),ap=(fap/P.ravel()[ap].sum()).astype('f4'),bk=bk.astype('f4'),chi=chi.astype('f4'),jx=coef[:,4].astype('f4'),jy=coef[:,5].astype('f4'),med=S.astype('f4'))
def star(geo,ra,de,pmra,pmde,pool,sectors=None):
  """list of (name, x, y, dict)"""
  hits=geo.find(ra,de,pmra,pmde)
  if sectors is not None: hits=[h for h in hits if int(h[0][1:5]) in sectors]
  jobs=[]
  for n,f,x,y in hits:
    z,x0,y0,row=cut(n,f,x,y); jobs.append((n,x,y,z,x0,y0,[pool.submit(row,j) for j in range(2*R+1)]))
  out=[]
  for n,x,y,z,x0,y0,F in jobs:
    try: C=np.array([g.result() for g in F])
    except Exception as e: print('fail',n,repr(e)[:100],flush=True); continue
    r=reduce_cut(C,x,y,x0,y0,z,ra,de)
    if r: out.append((n,x,y,r))
  return out
