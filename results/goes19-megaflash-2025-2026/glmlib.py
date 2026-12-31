"""GLM L2 LCFA reader and megaflash re-clustering (event-level, 330 ms / 16.5 km)."""
import io, re, time, datetime as dt, concurrent.futures as cf
import numpy as np, h5py, requests
from scipy.spatial import cKDTree
R=6371.0088; DX=16.5; DT=0.330
_s=requests.Session(); _s.mount('https://',requests.adapters.HTTPAdapter(pool_maxsize=32,max_retries=4))
def base(sat): return f'https://noaa-goes{sat}.s3.amazonaws.com/'
def lst(sat,prefix):
    out=[];tok=None
    while True:
        p={'list-type':'2','prefix':prefix,'max-keys':'1000'}
        if tok:p['continuation-token']=tok
        for a in range(6):
            try:
                r=_s.get(base(sat),params=p,timeout=60); r.raise_for_status(); break
            except Exception:
                if a==5: raise
                time.sleep(2**a)
        out+=re.findall(r'<Key>([^<]*)</Key>',r.text)
        m=re.search(r'<NextContinuationToken>([^<]*)<',r.text)
        if not m: return out
        tok=m.group(1).replace('&amp;','&')
def hour_keys(sat,t): return lst(sat,f'GLM-L2-LCFA/{t:%Y/%j/%H}/')
def get(sat,key):
    for a in range(6):
        try:
            r=_s.get(base(sat)+key,timeout=60); r.raise_for_status(); return r.content
        except Exception:
            if a==5: raise
            time.sleep(1.5**a)
def start(key):
    return dt.datetime.strptime(re.search(r'_s(\d{13})',key).group(1),'%Y%j%H%M%S')
E0=dt.datetime(2000,1,1,12)
def _u(v,sel=None):
    a=v[()]
    if v.attrs.get('_Unsigned') in (b'true','true') and a.dtype.kind=='i': a=a.astype(a.dtype.str.replace('i','u'))
    sf=float(np.ravel(v.attrs.get('scale_factor',[1.0]))[0]); of=float(np.ravel(v.attrs.get('add_offset',[0.0]))[0])
    return a.astype('f8')*sf+of
def parse(b,t0,events=True):
    """times in s relative to t0 (datetime)"""
    f=h5py.File(io.BytesIO(b),'r'); pt=float(f['product_time'][()])-(t0-E0).total_seconds()
    d={}
    d['fid']=f['flash_id'][()].astype('u2').astype('i8'); d['fqf']=f['flash_quality_flag'][()].astype('i2')
    d['ft0']=pt+_u(f['flash_time_offset_of_first_event']); d['ft1']=pt+_u(f['flash_time_offset_of_last_event'])
    d['gid']=f['group_id'][()].astype('u4').astype('i8'); d['gfid']=f['group_parent_flash_id'][()].astype('u2').astype('i8')
    d['gt']=pt+_u(f['group_time_offset']); d['glat']=_u(f['group_lat']); d['glon']=_u(f['group_lon']); d['gen']=_u(f['group_energy']); d['gar']=_u(f['group_area'])
    d['gqf']=f['group_quality_flag'][()].astype('i2')
    if events:
        d['egid']=f['event_parent_group_id'][()].astype('u4').astype('i8'); d['et']=pt+_u(f['event_time_offset'])
        d['elat']=_u(f['event_lat']); d['elon']=_u(f['event_lon'])
    # Early GOES-16 files overflow the 16-bit offset when a flash starts more than 5 s before its file, so
    # its first groups read 65536 ticks (25 s) late. The signature is a flash that ends before it starts.
    w=d['ft1']<d['ft0']; d['nwrap']=int(w.sum())
    if w.any():
        W=65536*float(np.ravel(f['group_time_offset'].attrs['scale_factor'])[0]); so=np.argsort(d['fid'],kind='stable')
        fi=so[np.clip(np.searchsorted(d['fid'][so],d['gfid']),0,len(so)-1)]; late=w[fi]&(d['fid'][fi]==d['gfid'])&(d['gt']>d['ft1'][fi]+0.01); d['gt'][late]-=W; d['ft0'][w]-=W
        if events:
            sg=np.argsort(d['gid'],kind='stable'); gi=sg[np.clip(np.searchsorted(d['gid'][sg],d['egid']),0,len(sg)-1)]; d['et'][late[gi]&(d['gid'][gi]==d['egid'])]-=W
    f.close(); return d
def merge(ds):
    """concatenate files; flashes/groups get global indices. gf: group->flash idx, eg: event->group idx"""
    o={k:[] for k in ('fqf','ft0','ft1','ffile','gt','glat','glon','gen','gar','gqf','gf','et','elat','elon','eg')}; nf=ng=0
    for i,d in enumerate(ds):
        if d is None or len(d['fid'])==0 or len(d['gid'])==0: continue
        so=np.argsort(d['fid'],kind='stable'); p=np.clip(np.searchsorted(d['fid'][so],d['gfid']),0,len(so)-1); gf=so[p]; ok=d['fid'][gf]==d['gfid']
        gf=np.where(ok,gf+nf,-1)
        for k in('fqf','ft0','ft1'): o[k].append(d[k])
        o['ffile'].append(np.full(len(d['fid']),i))
        for k in('gt','glat','glon','gen','gar','gqf'): o[k].append(d[k])
        o['gf'].append(gf)
        if 'egid' in d:
            sg=np.argsort(d['gid'],kind='stable'); p=np.clip(np.searchsorted(d['gid'][sg],d['egid']),0,len(sg)-1); g=sg[p]; ok=d['gid'][g]==d['egid']
            o['eg'].append(np.where(ok,g+ng,-1))
            for k in('et','elat','elon'): o[k].append(d[k])
        nf+=len(d['fid']); ng+=len(d['gid'])
    return {k:(np.concatenate(v) if v else np.zeros(0)) for k,v in o.items()}
def xyz(lat,lon):
    la,lo=np.radians(lat),np.radians(lon); return R*np.c_[np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)]
def gc(la1,lo1,la2,lo2):
    a=np.radians([la1,lo1,la2,lo2]); h=np.sin((a[2]-a[0])/2)**2+np.cos(a[0])*np.cos(a[2])*np.sin((a[3]-a[1])/2)**2; return 2*R*np.arcsin(np.sqrt(h))
def extent(lat,lon):
    """max great-circle separation, exact"""
    u,_=np.unique(np.c_[lat,lon],axis=0,return_index=True)
    X=xyz(u[:,0],u[:,1])
    if len(X)>60:
        # keep extreme points in many directions of the local tangent plane, plus exact check on that set
        c=X.mean(0); c/=np.linalg.norm(c); a=np.cross(c,[0,0,1.]); a/=np.linalg.norm(a); b=np.cross(c,a); P=np.c_[X@a,X@b]
        th=np.linspace(0,np.pi,361); D=P@np.array([np.cos(th),np.sin(th)]); k=np.unique(np.r_[D.argmax(0),D.argmin(0)]); X=X[k]; u=u[k]
    d=np.sqrt(((X[:,None]-X[None])**2).sum(-1)); i,j=np.unravel_index(d.argmax(),d.shape)
    return 2*R*np.arcsin(min(1,d[i,j]/2/R)),u[i],u[j]
def cluster(m,strict=True,min_bbox=None,maxgroups=400000,seeds=None):
    """Grow components from flashes that the ground system terminated (quality 3 or 5).
    strict: an edge needs a terminated flash at one end. loose: any two flashes."""
    ok=m['eg']>=0; ev=np.where(ok)[0]; ef=m['gf'][m['eg'][ev]]; k=ef>=0; ev=ev[k]; ef=ef[k]
    if not len(ev): return []
    P=np.c_[xyz(m['elat'][ev],m['elon'][ev])/DX,m['et'][ev]/DT]
    term=m['fqf']>=3
    s=np.where(term)[0] if seeds is None else np.asarray(seeds)
    if not len(s): return []
    order=np.argsort(ef,kind='stable'); st=np.searchsorted(ef[order],np.arange(len(m['fqf'])+1))
    tree=cKDTree(P); seen=np.zeros(len(m['fqf']),bool); comps=[]
    for s0 in s:
        if seen[s0]: continue
        comp=[s0]; seen[s0]=True; fr=[s0]
        inc=np.zeros(len(seen),bool) if False else None
        members={int(s0)}
        while fr:
            nxt=set()
            for f in fr:
                idx=order[st[f]:st[f+1]]
                if len(idx)==0: continue
                nb=tree.query_ball_point(P[idx],1.0,return_sorted=False)
                nf=np.unique(ef[np.concatenate([np.asarray(q,dtype=np.int64) for q in nb])])
                if strict and not term[f]: nf=nf[term[nf]]
                nxt.update(int(x) for x in nf if int(x) not in members)
            members|=nxt; fr=list(nxt)
            if len(members)>20000: break
        for x in members:
            if term[x] or not strict: seen[x]=True
        comps.append(np.fromiter(members,int))
    return comps
