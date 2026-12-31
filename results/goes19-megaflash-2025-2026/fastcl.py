"""Exact union-find form of glmlib.cluster: flashes joined when any event pair has
(d/16.5 km)^2+(dt/330 ms)^2<=1; strict edges need one ground-terminated flash."""
import numpy as np, numba as nb
from glmlib import xyz, DX, DT
@nb.njit(cache=True)
def _find(p,i):
    while p[i]!=i:
        p[i]=p[p[i]]; i=p[i]
    return i
@nb.njit(cache=True)
def _uf(x,y,z,t,f,term,nfl,cx,cy,cz,scale):
    """events sorted by time; hash on 3-D chord cells of side 1 (=16.5 km)"""
    n=len(t); H=1<<20; mask=H-1; head=np.full(H,-1,np.int64); nxt=np.full(n,-1,np.int64)
    ps=np.arange(nfl); pl=np.arange(nfl); r2=scale*scale
    for i in range(n):
        for a in range(-1,2):
            for b in range(-1,2):
                for c in range(-1,2):
                    X=cx[i]+a;Y=cy[i]+b;Z=cz[i]+c
                    h=((X*73856093)^(Y*19349663)^(Z*83492791))&mask
                    j=head[h]; prev=-1
                    while j!=-1:
                        if t[i]-t[j]>scale:   # everything older in this chain is out of reach
                            if prev==-1: head[h]=-1
                            else: nxt[prev]=-1
                            break
                        if f[i]!=f[j] and cx[j]==X and cy[j]==Y and cz[j]==Z:
                            fi=f[i];fj=f[j]
                            tm=term[fi] or term[fj]
                            rl=_find(pl,fi)!=_find(pl,fj); rs=tm and _find(ps,fi)!=_find(ps,fj)
                            if rl or rs:
                                dt=t[i]-t[j]; d=(x[i]-x[j])**2+(y[i]-y[j])**2+(z[i]-z[j])**2+dt*dt
                                if d<=r2:
                                    if rl: pl[_find(pl,fi)]=_find(pl,fj)
                                    if rs: ps[_find(ps,fi)]=_find(ps,fj)
                        prev=j; j=nxt[j]
        h=((cx[i]*73856093)^(cy[i]*19349663)^(cz[i]*83492791))&mask
        nxt[i]=head[h]; head[h]=i
    for i in range(nfl):
        ps[i]=_find(ps,i); pl[i]=_find(pl,i)
    return ps,pl
def labels(m,scale=1.0,shift=None,dx=DX,dtm=DT):
    """return (strict,loose) component label per flash. shift: optional per-flash time offsets (s)"""
    nfl=len(m['fqf']); g=m['eg']; ok=g>=0; f=np.where(ok,m['gf'][np.where(ok,g,0)],-1); k=np.where(f>=0)[0]
    f=f[k].astype(np.int64); t=m['et'][k]
    if shift is not None: t=t+shift[f]
    o=np.argsort(t,kind='stable'); k=k[o]; f=f[o]; t=t[o]/dtm
    P=xyz(m['elat'][k],m['elon'][k])/dx; C=np.floor(P/max(scale,1e-9)).astype(np.int64)
    return _uf(P[:,0],P[:,1],P[:,2],t,f,(m['fqf']>=3),nfl,C[:,0],C[:,1],C[:,2],float(scale))
