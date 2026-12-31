"""SPHEREx Level-2 single-exposure point-source photometry (detectors 5 and 6)."""
import numpy as np, io, warnings, time
from scipy import ndimage as nd
from scipy.special import erf
from astropy.io import fits
from astropy.wcs import WCS
from rget import S
warnings.filterwarnings('ignore')
B='https://nasa-irsa-spherex.s3.amazonaws.com/'
PIXSR=(6.15/206264.806)**2     # nominal pixel solid angle; cancels in epoch ratios
TOUJY=PIXSR*1e12
SIG=0.72                       # px, Gaussian core; pixel-integrated
def get(k,a,b):
    for t in range(6):
        try:
            r=S().get(B+k,headers={'Range':f'bytes={a}-{b-1}'},timeout=60)
            if r.status_code in(200,206) and len(r.content)==b-a: return r.content
            if r.status_code==404: break
        except Exception: pass
        time.sleep(1.5*2**t)
    raise IOError(k)
def load(k):
    d=get(k,0,16672320); h=fits.Header.fromstring(d[2880:25920].decode('ascii'))
    im=np.frombuffer(d,'>f4',2040*2040,25920).reshape(2040,2040).astype('f4')*TOUJY
    return im,h
def background(im,n=34):
    m=im.shape[0]//n; q=im.reshape(m,n,m,n).swapaxes(1,2).reshape(m,m,-1)
    q=np.where(np.isfinite(q),q,np.nan); b=np.nanmedian(q,2); s=1.4826*np.nanmedian(abs(q-b[...,None]),2)
    b=np.where(np.isfinite(b),b,np.nanmedian(b)); s=np.where(np.isfinite(s),s,np.nanmedian(s))
    b=nd.median_filter(b,3); z=lambda a:nd.zoom(a,n,order=1,mode='nearest',grid_mode=True)
    return z(b).astype('f4'),z(nd.median_filter(s,3)).astype('f4')
def prof(d): # pixel-integrated 1-D Gaussian at offsets d
    r=np.sqrt(2)*SIG; return .5*(erf((d+.5)/r)-erf((d-.5)/r))
OFF=np.arange(-2,3)
def psfphot(res,sd,x,y):
    ix,iy=np.rint(x).astype(int),np.rint(y).astype(int); ok=(ix>2)&(iy>2)&(ix<2037)&(iy<2037)
    f=np.full(len(x),np.nan);e=f.copy();c=f.copy()
    ix,iy=ix[ok],iy[ok]; YY=iy[:,None,None]+OFF[None,:,None]; XX=ix[:,None,None]+OFF[None,None,:]
    d=res[YY,XX]; P=prof(OFF[None,:]+(iy-y[ok])[:,None])[:,:,None]*prof(OFF[None,:]+(ix-x[ok])[:,None])[:,None,:]
    good=np.isfinite(d); d=np.where(good,d,0); w=P*good; n=(w*P).sum((1,2)); ff=(w*d).sum((1,2))/n
    s=sd[iy,ix]; f[ok]=ff; e[ok]=s/np.sqrt(n); r=(d-ff[:,None,None]*P)*good; c[ok]=np.sqrt((r**2).sum((1,2))/np.maximum(good.sum((1,2))-3,1))/np.hypot(s,.1*abs(ff))
    f[ok]=np.where(good[:,1:4,1:4].all((1,2)),f[ok],np.nan)
    return f,e,c
