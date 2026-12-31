"""Forced photometry at fixed sky positions in SPHEREx Level-2 images, and wavelength-matched differences between passes."""
import numpy as np,pandas as pd,warnings,concurrent.futures as cf,struct
from astropy.wcs import WCS
from astropy.io import fits
from scipy.interpolate import RectBivariateSpline
from spxlib import get,psfphot,TOUJY
warnings.filterwarnings('ignore')
I=None; INDEX='index.csv'   # written by index.py 5 index.csv
def index():
    global I
    if I is None: I=pd.read_csv(INDEX)
    return I
def pix5(ra,dec,J):
    r,d,d0=np.radians(ra-J.ra.values),np.radians(dec),np.radians(J.dec.values); c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(r)
    xi,et=np.degrees(np.cos(d)*np.sin(r)/c),np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(r))/c); c=np.where(c<=0,-1,c)
    D=J.pc11*J.pc22-J.pc12*J.pc21; x=(J.pc22*xi-J.pc12*et)/D; y=(-J.pc21*xi+J.pc11*et)/D; ok=(c>0)
    return x.values,y.values,ok
OFFS={}
def offsets(det):
    """pixel offset of detector `det` centre in detector-5 pixel frame, from one real pair of headers"""
    if det==5: return 0.,0.
    if det not in OFFS:
        J=index().iloc[[1000]]; k=J.path.iloc[0].replace('/5/',f'/{det}/').replace('D5_spx',f'D{det}_spx'); h=fits.Header.fromstring(get(k,2880,25920).decode()); x,y,_=pix5(h['CRVAL1'],h['CRVAL2'],J); OFFS[det]=(x[0],y[0])
    return OFFS[det]
ANG=np.arange(8)*np.pi/4
def one(a):
    k,ra,dec,ctl=a
    try:
        h=fits.Header.fromstring(get(k,2880,25920).decode()); w=WCS(h); x,y=w.all_world2pix([ra],[dec],0,quiet=True); x,y=x[0],y[0]
        if not(12<x<2027 and 12<y<2027): return None
        y0=max(0,int(y)-36); y1=min(2040,int(y)+37); b=get(k,25920+y0*8160,25920+y1*8160); im=np.frombuffer(b,'>f4').reshape(y1-y0,2040).astype('f8')*TOUJY; x0=max(0,int(x)-36); im=im[:,x0:min(2040,int(x)+37)]
        yy,xx=np.mgrid[:im.shape[0],:im.shape[1]]; r=np.hypot(xx-(x-x0),yy-(y-y0)); an=im[(r>7)&(r<30)]; bg=np.nanmedian(an); s=1.4826*np.nanmedian(abs(an-bg)); an=an[abs(an-bg)<4*s]; bg=np.nanmedian(an); s=1.4826*np.nanmedian(abs(an-bg))
        res=im-bg; xs,ys=[x-x0],[y-y0]
        if ctl:  # eight fixed sky positions 30 arcsec away
            cx,cy=w.all_world2pix(ra+30/3600*np.sin(ANG)/np.cos(np.radians(dec)),dec+30/3600*np.cos(ANG),0,quiet=True); xs+=list(cx-x0); ys+=list(cy-y0)
        xs,ys=np.array(xs),np.array(ys); pad=np.full((res.shape[0]+8,res.shape[1]+8),np.nan); pad[4:-4,4:-4]=res
        # psfphot assumes full frame limits
        big=pad; f,e,c=psf_small(big,s,xs+4,ys+4)
        return dict(path=k,mjd=h['MJD-AVG'],x=x,y=y,f=f[0],e=e[0],c=c[0],bg=bg,**({'ctl':f[1:]} if ctl else {}))
    except Exception as ex: return dict(path=k,err=repr(ex)[:80])
from spxlib import prof,OFF
def psf_small(res,s,x,y):
    ix,iy=np.rint(x).astype(int),np.rint(y).astype(int); d=res[iy[:,None,None]+OFF[None,:,None],ix[:,None,None]+OFF[None,None,:]]
    P=prof(OFF[None,:]+(iy-y)[:,None])[:,:,None]*prof(OFF[None,:]+(ix-x)[:,None])[:,None,:]; g=np.isfinite(d); d0=np.where(g,d,0); n=(P*P*g).sum((1,2)); f=(P*d0).sum((1,2))/n; e=s/np.sqrt(n)
    c=np.sqrt((((d0-f[:,None,None]*P)*g)**2).sum((1,2))/22)/np.hypot(s,.1*abs(f)); f[~g[:,1:4,1:4].all((1,2))]=np.nan; return f,e,c
# central wavelength along the detector's y axis (um), from the spectral WCS of one file per detector
LAM={}
def lam(det,x,y):
    if det not in LAM:
        k=index().path.iloc[1000].replace('/5/',f'/{det}/').replace('D5_spx',f'D{det}_spx')
        import requests,rget; r=rget.S().get('https://nasa-irsa-spherex.s3.amazonaws.com/'+k,headers={'Range':'bytes=-14400'}).content; i=r.rfind(b"XTENSION= 'BINTABLE'"); T=fits.open(__import__('io').BytesIO(fits.PrimaryHDU().header.tostring().encode()+r[i:]))[1].data[0]
        X,Y,V=np.array(T[0]).ravel().astype(float),np.array(T[1]).ravel().astype(float),np.array(T[2]); LAM[det]=(X,Y,V)
    X,Y,V=LAM[det]; return RectBivariateSpline(Y,X,V[:,:,0],kx=1,ky=1).ev(y,x)
def forced(ra,dec,det,ctl=False,workers=32):
    J=index(); J=J[(abs(J.dec-dec)<8)]; x,y,ok=pix5(ra,dec,J); ox,oy=offsets(det); s=ok&(abs(x-ox)<1040)&(abs(y-oy)<1040); P=J.path[s].str.replace('/5/',f'/{det}/',regex=False).str.replace('D5_spx',f'D{det}_spx',regex=False)
    with cf.ThreadPoolExecutor(workers) as ex: O=[o for o in ex.map(one,[(k,ra,dec,ctl) for k in P]) if o]
    T=pd.DataFrame(O); 
    if 'err' in T: T=T[T['mjd'].notna()]
    T['lam']=lam(det,T.x.values,T.y.values); T['det']=det; return T.sort_values('mjd')
def passes(T):
    T=T[T.f.notna()]; v=(T.mjd.diff()>40).cumsum(); g=T.groupby(v); r=g.agg(t0=('mjd','min'),t1=('mjd','max'),n=('f','size'),f=('f','median'),sd=('f','std'),e=('e','median'),c=('c','median')); r['err']=np.maximum(1.2533*r.sd,r.e)/np.sqrt(r.n); return r.reset_index(drop=True)
def matched(T,hi,lo,nb=6):
    """wavelength-matched flux difference between two passes given as (t0,t1) windows"""
    T=T[T.f.notna()&(T.c<1.5)]; a=T[(T.mjd>=hi[0]-3)&(T.mjd<=hi[1]+3)]; b=T[(T.mjd>=lo[0]-3)&(T.mjd<=lo[1]+3)]
    if len(a)<4 or len(b)<4: return dict(n_hi=len(a),n_lo=len(b),df=np.nan,edf=np.nan,ratio=np.nan)
    ed=np.linspace(T.lam.min(),T.lam.max()+1e-6,nb+1); D=[];W=[];FH=[];FL=[]
    for p,q in zip(ed,ed[1:]):
        u,v=a[(a.lam>=p)&(a.lam<q)],b[(b.lam>=p)&(b.lam<q)]
        if len(u) and len(v): D.append(u.f.median()-v.f.median()); W.append(1/((u.e.median()**2+(.03*u.f.median())**2)/len(u)+(v.e.median()**2+(.03*v.f.median())**2)/len(v))); FH.append(u.f.median()); FL.append(v.f.median())
    if len(D)<2: return dict(n_hi=len(a),n_lo=len(b),df=np.nan,edf=np.nan,ratio=np.nan)
    D,W=np.array(D),np.array(W); m=(D*W).sum()/W.sum(); e=1/np.sqrt(W.sum())
    return dict(n_hi=len(a),n_lo=len(b),df=m,edf=e,ratio=sum(FH)/max(sum(FL),1e-9),sd=float(np.std(D)))
