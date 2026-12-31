"""ABI band-13 cloud-top temperature under every GLM group. python cloud.py SAT npz ISO_START OUT.json"""
import sys,io,re,json,hashlib,datetime as dt,numpy as np,h5py
from glmlib import *
def abi(sat,t0,prod='ABI-L2-CMIPF'):
    ks=[]
    for h in(-1,0,1): ks+=[k for k in lst(sat,f'{prod}/{t0+dt.timedelta(hours=h):%Y/%j/%H}/') if 'C13_' in k]
    mid=lambda k:start(k)+dt.timedelta(minutes=5)
    k=min(ks,key=lambda k:abs((mid(k)-t0).total_seconds())); b=get(sat,k); f=h5py.File(io.BytesIO(b),'r')
    x=_v(f['x']);y=_v(f['y']); v=f['CMI']; bt=v[()].astype(float); bt[v[()]==v.attrs['_FillValue'][0]]=np.nan; bt=bt*v.attrs['scale_factor'][0]+v.attrs['add_offset'][0]
    g=f['goes_imager_projection'].attrs; return k,hashlib.sha256(b).hexdigest(),x,y,bt,float(g['longitude_of_projection_origin'][0])
def _v(d): return d[()].astype(float)*d.attrs['scale_factor'][0]+d.attrs['add_offset'][0]
def fixed(lat,lon,lon0):
    a=6378.137;b=6356.75231414;H=42164.16;e2=1-b*b/a/a; la=np.radians(lat);l=np.radians(np.asarray(lon)-lon0); pc=np.arctan(b*b/a/a*np.tan(la)); rc=b/np.sqrt(1-e2*np.cos(pc)**2)
    sx=H-rc*np.cos(pc)*np.cos(l); sy=-rc*np.cos(pc)*np.sin(l); sz=rc*np.sin(pc); return np.arcsin(-sy/np.sqrt(sx*sx+sy*sy+sz*sz)),np.arctan(sz/sx)
def sample(bt,x,y,lat,lon,lon0,win=3):
    X,Y=fixed(lat,lon,lon0); i=np.round((X-x[0])/(x[1]-x[0])).astype(int); j=np.round((Y-y[0])/(y[1]-y[0])).astype(int)
    o=np.full(len(i),np.nan); ok=(i>win)&(i<len(x)-win-1)&(j>win)&(j<len(y)-win-1)
    for q in np.where(ok)[0]:
        w=bt[j[q]-win:j[q]+win+1,i[q]-win:i[q]+win+1]; o[q]=np.nan if np.isnan(w).all() else np.nanmedian(w)
    return o
_C={}
def screen(sat,t0,lat,lon):
    """fraction of 0.01-degree group cells over cloud colder than 235 K, and the image used"""
    slot=(sat,int(t0.timestamp()//600))
    if slot not in _C: _C.clear(); _C[slot]=abi(sat,t0)
    k,h,x,y,bt,lon0=_C[slot]; u=np.unique(np.round(np.c_[lat,lon],2),axis=0); s=sample(bt,x,y,u[:,0],u[:,1],lon0)
    return dict(f235=round(float((s<235).mean()),4),btmax=None if np.isnan(s).all() else round(float(np.nanmax(s)),1),cells=len(u),abi=k.split('/')[-1])
if __name__=='__main__':
    sat=int(sys.argv[1]); d=np.load(sys.argv[2]); t0=dt.datetime.fromisoformat(sys.argv[3]); k,h,x,y,bt,lon0=abi(sat,t0)
    u=np.unique(np.round(np.c_[d['lat'],d['lon']],2),axis=0); s=sample(bt,x,y,u[:,0],u[:,1],lon0); q=lambda a:round(float(np.nanquantile(s,a)),1)
    r=dict(abi_key=k,raw_sha256=h,cells=len(u),bt_median=q(.5),bt_q90=q(.9),bt_q95=q(.95),bt_max=q(1),frac_below_235=float((s<235).mean()),frac_below_253=float((s<253).mean())); 
    rng=np.random.default_rng(1); 
    json.dump(r,open(sys.argv[4],'w'),indent=1); print(r)
