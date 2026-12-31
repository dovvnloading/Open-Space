"""Falsification tests on one lead, from raw files.
python deep.py SAT ISO_START_UTC NAME OUTDIR"""
import sys,json,os,hashlib,datetime as dt,numpy as np,concurrent.futures as cf
from glmlib import *; from fastcl import labels
from scipy.spatial import cKDTree
def load(sat,t0,before,after):
    a=t0-dt.timedelta(seconds=before); b=t0+dt.timedelta(seconds=after); h=a.replace(minute=0,second=0,microsecond=0); ks=[]
    while h<=b: ks+=hour_keys(sat,h); h+=dt.timedelta(hours=1)
    ks=sorted(k for k in ks if a-dt.timedelta(seconds=20)<=start(k)<=b)
    with cf.ThreadPoolExecutor(16) as ex: bs=list(ex.map(lambda k:get(sat,k),ks))
    rec=[dict(url=base(sat)+k,bytes=len(x),raw_sha256=hashlib.sha256(x).hexdigest()) for k,x in zip(ks,bs)]
    return merge([parse(x,t0) for x in bs]),rec
def ext_of(m,lab,l,gmask=None):
    g=np.where((m['gf']>=0)&(lab[np.maximum(m['gf'],0)]==l))[0]
    if gmask is not None: g=g[gmask[g]]
    return (extent(m['glat'][g],m['glon'][g]) if len(g) else (0,None,None)),g
def sub(m,keep):
    """dataset restricted to a set of flashes (labels keep full indexing)"""
    q=dict(m); e=m['eg']; f=np.where(e>=0,m['gf'][np.maximum(e,0)],-1); k=(f>=0)&keep[np.maximum(f,0)]
    for c in('et','elat','elon','eg'): q[c]=m[c][k]
    return q
def biggest(m,lab,g0):
    """largest extent among components made from groups g0"""
    l=lab[m['gf'][g0]]; best=(0,)
    for u in np.unique(l):
        q=g0[l==u]
        if len(q)<2: continue
        e=extent(m['glat'][q],m['glon'][q])[0]
        if e>best[0]: best=(e,int(u))
    return best[0]
def sunangle(sat_lon,t,lat,lon):
    n=(t-dt.datetime(2000,1,1,12)).total_seconds()/86400; g=np.radians(357.529+.98560028*n); q=280.459+.98564736*n; L=np.radians(q+1.915*np.sin(g)+.02*np.sin(2*g)); e=np.radians(23.439-3.6e-7*n)
    ra=np.arctan2(np.cos(e)*np.sin(L),np.cos(L)); de=np.arcsin(np.sin(e)*np.sin(L)); gm=np.radians((280.46061837+360.98564736629*n)%360)
    sl=ra-gm; s=np.array([np.cos(de)*np.cos(sl),np.cos(de)*np.sin(sl),np.sin(de)])
    S=42164.*np.array([np.cos(np.radians(sat_lon)),np.sin(np.radians(sat_lon)),0]); p=xyz(np.array([lat]),np.array([lon]))[0]
    a=lambda u,v:float(np.degrees(np.arccos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v),-1,1))))
    zen=a(p,s); refl=2*(p/R@s)*(p/R)-s
    return dict(sun_zenith_deg=zen,sun_to_nadir_from_satellite_deg=a(-S,s),sun_to_target_from_satellite_deg=a(p-S,s),glint_angle_deg=a(refl,S-p))
def analyse(sat,t0,name,out,nshift=200,seed=20261231):
    os.makedirs(out,exist_ok=True); m,rec=load(sat,t0,650,700); ls,ll=labels(m)
    near=np.where((m['gt']>-0.3)&(m['gt']<30)&(m['gf']>=0))[0]; lab=ls[m['gf'][near]]; best=None
    for u in np.unique(lab):
        q=near[lab==u]; 
        if abs(m['gt'][q].min())>0.25: continue
        e=extent(m['glat'][q],m['glon'][q])[0]
        if best is None or e>best[0]: best=(e,u)
    L=best[1]; (km,p1,p2),g=ext_of(m,ls,L); T=m['gt'][g]; fl=np.unique(m['gf'][g]); r=dict(name=name,sat=sat,start=(t0+dt.timedelta(seconds=float(T.min()))).isoformat(),km=float(km),dur=float(np.ptp(T)),p1=list(map(float,p1)),p2=list(map(float,p2)),n_groups=len(g),n_l2_flashes=len(fl),n_terminated=int((m['fqf'][fl]>=3).sum()))
    r['loose_km']=float(ext_of(m,ll,ll[fl[0]])[0][0])
    isL=np.zeros(len(m['fqf']),bool); isL[fl]=True; only=sub(m,isL)
    r['scale']={str(s):float(biggest(only,labels(only,s)[0],g)) for s in(1.0,.9,.8,.7,.6,.5,.4)}
    # group centroid clustering
    # single-constituent deletion
    dl=[]
    for f in fl:
        k=isL.copy(); k[f]=False; q=sub(m,k); dl.append(biggest(q,labels(q)[0],g[m['gf'][g]!=f]))
    dl=np.array(dl); r['delete_one']=dict(min_km=float(dl.min()),n_drop_gt50km=int((dl<km-50).sum()),n=len(dl),second=float(np.sort(dl)[1]) if len(dl)>1 else None)
    # dim-group removal
    en=m['gen'][g]
    r['dim_removed']={}
    for f in(.1,.25,.5):
        thr=np.quantile(en,f); ok=m['gen']>=thr; q=sub(m,isL); q['eg']=q['eg'].copy(); kk=ok[q['eg']]
        for c in('et','elat','elon','eg'): q[c]=q[c][kk]
        r['dim_removed'][str(f)]=float(biggest(q,labels(q)[0],g[en>=thr]))
    # chance attachment: slide the flash through its own storm
    rng=np.random.default_rng(seed); off=rng.uniform(20,600,nshift)*rng.choice([-1,1],nshift); ex=[]
    box=(m['glat']>m['glat'][g].min()-3)&(m['glat']<m['glat'][g].max()+3)&(m['glon']>m['glon'][g].min()-3)&(m['glon']<m['glon'][g].max()+3)&(m['gf']>=0)
    lf=np.zeros(len(isL),bool); lf[np.unique(m['gf'][box])]=True; loc=sub(m,lf|isL)
    ev_t=loc['et']; f_ev=m['gf'][loc['eg']]
    for o in off:
        k=(isL[f_ev])|((ev_t>T.min()+o-1)&(ev_t<T.max()+o+1)); q=dict(loc)
        for c in('et','elat','elon','eg'): q[c]=loc[c][k]
        sh=np.where(isL,o,0.); lb=labels(q,shift=sh)[0]; u=lb[fl[0]]; w=np.unique(m['gf'][q['eg']]); w=w[lb[w]==u]; gg=np.where(np.isin(m['gf'],w))[0]
        ex.append(extent(m['glat'][gg],m['glon'][gg])[0]-km)
    ex=np.array(ex); r['slide']=dict(n=nshift,median_gain_km=float(np.median(ex)),q95_gain_km=float(np.quantile(ex,.95)),max_gain_km=float(ex.max()),frac_gain_gt10km=float((ex>10).mean()),frac_gain_gt50km=float((ex>50).mean()),gains=[round(float(x),1) for x in np.sort(ex)[::-1][:40]])
    # territory growth: distance from each group to the nearest earlier group of the flash
    o=np.argsort(T,kind='stable'); X=xyz(m['glat'][g[o]],m['glon'][g[o]]); tt=T[o]-T.min(); fr=np.unique(np.round(tt,3)); jump=np.zeros(len(o)); pt=0
    b=np.searchsorted(tt,np.arange(0,tt[-1]+.02,.02)); 
    for i in range(1,len(b)):
        a_,b_=b[i-1],b[i]
        if a_==0 or a_==b_: continue
        jump[a_:b_]=cKDTree(X[:a_]).query(X[a_:b_])[0]
    r['growth']=dict(max_jump_km=float(jump.max()),n_jump_gt30km=int((jump>30).sum()),jumps_gt30=[[round(float(tt[i]),3),round(float(jump[i]),1),round(float(m['glat'][g[o[i]]]),2),round(float(m['glon'][g[o[i]]]),2)] for i in np.where(jump>30)[0][:20]])
    cum=[]
    for s in np.arange(.5,tt[-1]+.5,.5): k=tt<=s; cum.append([float(s),round(float(extent(m['glat'][g[o[k]]],m['glon'][g[o[k]]])[0]),1)])
    r['extent_vs_time']=cum
    r['sun']=sunangle({16:-75.2,17:-137.2,18:-137.0,19:-75.2}[sat],t0,float(np.median(m['glat'][g])),float(np.median(m['glon'][g])))
    r['group_quality_nonzero']=int((m['gqf'][g]!=0).sum()); r['inputs']=rec
    np.savez_compressed(f'{out}/{name}.npz',t=T,lat=m['glat'][g],lon=m['glon'][g],energy=m['gen'][g],area=m['gar'][g],flash=m['gf'][g])
    json.dump(r,open(f'{out}/{name}.json','w'),indent=1); return r
if __name__=='__main__':
    r=analyse(int(sys.argv[1]),dt.datetime.fromisoformat(sys.argv[2]),sys.argv[3],sys.argv[4]); r.pop('inputs'); r['slide'].pop('gains'); print(json.dumps(r))
