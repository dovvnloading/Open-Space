"""Order used: rload.py (fetch), nb.py (neighbours), review.py (main), r2-r8.py (follow-up), null.py, write.py (verdicts.json).
Independent referee re-analysis. Own detrending: event-by-event local quadratic + box least squares on the RAW PRF flux
(and on a hand-made aperture flux from the pixels), robust sector noise scaling, phase scans, sector tables, own difference images."""
import sys,os,pickle,json
os.environ['HZ']='/home/user/hz'
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
C='/home/claude/open-space/results/temperate-red-dwarf-planets-2026'; sys.path.insert(0,C)
import numpy as np,pandas as pd,phot,warnings; warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from concurrent.futures import ProcessPoolExecutor
O='/home/user/hz/review/'; ST=10/1440.
mad=lambda x:1.4826*np.median(np.abs(x-np.median(x)))
def t14(P,M,R,k=.08): rho=M/R**3; a=4.2083*(P**2*rho)**(1/3.); return 24*P/np.pi*np.arcsin((1+k)/a)
def clean(q,x,F):
  """quality cuts, upward-outlier (flare) clip, 10-min bins; no detrending"""
  t=q['t']; bk=q['bk']; ok=np.isfinite(x)&(bk-np.median(bk)<max(6*mad(bk),.35*max(np.median(bk),60)))&(q['chi']<np.median(q['chi'])+6*mad(q['chi']))
  for j in('jx','jy'): ok&=np.abs(q[j]-np.median(q[j]))<8*mad(q[j])+1e-9
  g=np.nonzero(np.diff(t)>.25)[0]
  for i in g: ok&=~((t>t[i]-.1)&(t<=t[i]))&~((t>=t[i+1])&(t<t[i+1]+.15))
  ok&=(t>t[0]+.15)&(t<t[-1]-.1); t=t[ok]; x=x[ok]/F; s=1.048*np.median(np.abs(np.diff(x)))
  if len(t)<150: return None
  # running median 0.25 d for outliers only
  m=pd.Series(x,index=pd.to_timedelta(t,unit='D')).rolling('6h',center=True).median().values
  b=(x-m>4*s); b|=np.r_[False,b[:-1]]; b|=(np.abs(x-m)>12*s); t,x=t[~b],x[~b]
  u,iv,n=np.unique(np.floor(t/ST).astype(int),return_inverse=True,return_counts=True)
  return np.bincount(iv,t)/n,np.bincount(iv,x)/n,s/np.sqrt(n)
def harm(t,x,e):
  """remove strong fast rotation (P<2.5 d) by a 4-harmonic fit, only when dominant"""
  T=t[-1]-t[0]; y=x-pd.Series(x,index=pd.to_timedelta(t,unit='D')).rolling('3D',center=True).median().values; info=[]
  for it in range(3):
    fr=np.arange(.4,8,.1/T); ph=2*np.pi*np.outer(fr,t-t[0]); c=np.cos(ph)@y; s=np.sin(ph)@y; pw=(c*c+s*s)/len(t)/mad(np.diff(y)/2**.5)**2; i=pw.argmax()
    if pw[i]<60: break
    f=fr[i]; z=(t-t.mean())/T; B=[np.ones(len(t))]
    for k in range(1,5): B+=[np.cos(k*2*np.pi*f*t),np.sin(k*2*np.pi*f*t)]
    B=np.array(B+[B[1]*z,B[2]*z,B[3]*z,B[4]*z]).T; k=np.ones(len(t),bool)
    for _ in range(4): co=np.linalg.lstsq(B[k],y[k],rcond=None)[0]; r=y-B@co; k=np.abs(r)<3.5*mad(r)
    y=y-B@co; x=x-B@co; info.append((round(1/f,3),round(float(np.std(B@co))*100,2)))
  return x,info
def series(t,x,e,D,W,deg=2):
  """for every 10-min centre: box depth (positive = dip) with local polynomial, window +-W days; D days"""
  seg=np.cumsum(np.r_[0,np.diff(t)>.25]); G=np.arange(np.floor(t[0]/ST),np.ceil(t[-1]/ST)+1)*ST; n=len(t); w=1/e**2
  lo=np.searchsorted(t,G-W);hi=np.searchsorted(t,G+W);a=np.searchsorted(t,G-D/2);b=np.searchsorted(t,G+D/2)
  # guard: exclude ingress/egress slop right outside the box
  a2=np.searchsorted(t,G-D/2-ST);b2=np.searchsorted(t,G+D/2+ST)
  t0=G; tr=t-t.mean(); K=2*deg+1
  cw=[np.r_[0,np.cumsum(w*tr**k)] for k in range(K)]; cx=[np.r_[0,np.cumsum(w*x*tr**k)] for k in range(deg+1)]; cn=np.r_[0,np.cumsum(w)]
  g=G-t.mean(); from math import comb
  def mom(c,l,h,kmax):
    raw=[c[k][h]-c[k][l] for k in range(kmax)]; return [sum(comb(k,j)*(-g)**(k-j)*raw[j] for j in range(k+1)) for k in range(kmax)]
  out_w=[p-q for p,q in zip(mom(cw,lo,hi,K),mom(cw,a2,b2,K))]; out_x=[p-q for p,q in zip(mom(cx,lo,hi,deg+1),mom(cx,a2,b2,deg+1))]
  in_w=mom(cw,a,b,deg+1); in_x=mom(cx,a,b,1)
  nin=b-a; nl=a2-lo; nr=hi-b2; need=max(1,.55*D/np.median(np.diff(t))); ok=(nin>=need)&(nl>=need)&(nr>=need)&(in_w[0]>0)
  d=np.full(len(G),np.nan);v=d.copy()
  for i in np.nonzero(ok)[0]:
    M=np.array([[out_w[r+c][i] for c in range(deg+1)] for r in range(deg+1)]); y=np.array([out_x[r][i] for r in range(deg+1)]); sc=np.array([W**r for r in range(deg+1)]); M=M/np.outer(sc,sc)
    try: Mi=np.linalg.inv(M)
    except Exception: continue
    c=Mi@(y/sc); h=np.array([in_w[r][i]/in_w[0][i] for r in range(deg+1)])/sc; d[i]=h@c-in_x[0][i]/in_w[0][i]; v[i]=1/in_w[0][i]+h@Mi@h
  k=np.isfinite(d)&(v>0)&(v<6*np.nanmedian(v)); G,d,v=G[k],d[k],v[k]; z=d/np.sqrt(v); b=max(1,mad(z))
  # local noise
  q=(G//1.5).astype(int); sc=np.full(len(G),b)
  for u in np.unique(q):
    m=q==u
    if m.sum()>20: sc[m]=max(b,.5*b+.5*np.percentile(np.abs(z[m]),68.3))
  return G,d,v*sc**2
class S: pass
def prepare(L,F,key='f'):
  Q=[]
  for n,x,y,q in L:
    if key=='my':
      w=9; yy,xx=np.mgrid[0:w,0:w]; r=np.hypot(xx-x,yy-y).ravel(); p=q['pix']; bd=(r>3.2)&(r<4.9); ap=r<1.5
      f=(p[:,ap]-np.median(p[:,bd],1)[:,None]).sum(1).astype(float); P=phot.prf(xx-x,yy-y).ravel()[ap].sum(); f=(f-np.median(f))/P
    else: f=q[key].astype(float)
    c=clean(q,f,F)
    if c is None: continue
    t,x_,e=c; x_,info=harm(t,x_,e); Q.append((n,t,x_,e,info))
  return Q
def ser(Q,D,mult=3.,deg=2): W=max(mult*D/24,.16); return [(n,)+series(t,x,e,D/24,W,deg) for n,t,x,e,_ in Q]
def events(Z,P,t0,clip=None):
  R=[]
  for n,G,d,v in Z:
    m=np.round((G-t0)/P); dt=G-t0-m*P
    for e in np.unique(m[np.abs(dt)<=ST*.75]):
      i=np.nonzero(m==e)[0]; i=i[np.argmin(np.abs(dt[i]))]; R.append((e,d[i],v[i],int(n[1:5]),G[i]))
  return np.array(R,float).reshape(-1,5)
def comb_(E):
  if not len(E): return np.nan,np.inf,0.
  w=1/E[:,2]; d=(w*E[:,1]).sum()/w.sum(); return d,w.sum()**-.5,d*w.sum()**.5
def scan(Z,P,t0,D):
  """significance at every phase (step D/3) at fixed P"""
  ph=np.arange(0,P,D/24/3); return ph,np.array([comb_(events(Z,P,t0+a))[2] for a in ph])
def fastfold(Z,P,D):
  """max over phase, and -min, of combined significance at period P (binned, step D/3)"""
  G=np.concatenate([z[1] for z in Z]);d=np.concatenate([z[2] for z in Z]);v=np.concatenate([z[3] for z in Z]); nb=int(P/(D/24/3)); stp=ST
  return G,d,v
def refine(Z,P,t0,D,T):
  Eb=None;best=-9; tm=np.median(np.concatenate([z[1] for z in Z])); n=round((tm-t0)/P); tc=t0+n*P
  for p in P+np.linspace(-1,1,9)*.5*D/24*P/T:
    for o in np.arange(-.5*D/24,.5*D/24+1e-9,ST):
      s=comb_(events(Z,p,tc+o))[2]
      if s>best: best=s;b=(p,tc+o)
  return b
def diffimg(L,P,t0,D,F):
  """weighted mean (out - in) image in each sector; then chi2 of a PRF at any sky offset"""
  h=D/48; out=[]
  for n,x,y,q in L:
    t=q['t']; m=np.round((t-t0)/P); d=t-t0-m*P; g=(q['bk']-np.median(q['bk'])<max(6*mad(q['bk']),.35*max(np.median(q['bk']),60)))&(q['chi']<np.median(q['chi'])+6*mad(q['chi'])); A=[];V=[]; dt=np.median(np.diff(t))
    for e in np.unique(m):
      i=g&(m==e)&(np.abs(d)<h*.95); o=g&(m==e)&(np.abs(d)>h*1.3)&(np.abs(d)<max(3.5*h,h+.07))
      if i.sum()*dt<h or (o&(d<0)).sum()*dt<.8*h or (o&(d>0)).sum()*dt<.8*h: continue
      B=np.c_[np.ones(o.sum()),d[o]]; c=np.linalg.lstsq(B,q['pix'][o],rcond=None)[0]; r=q['pix'][o]-B@c
      A.append(c[0]+c[1]*d[i].mean()-q['pix'][i].mean(0)); V.append(np.maximum(r.var(0),np.median(r.var(0))*.2)*(1/i.sum()+1/o.sum()))
    if A:
      A=np.array(A);V=np.array(V); ww=1/V; out.append((n,x,y,q['wcs'],(A*ww).sum(0)/ww.sum(0),1/ww.sum(0),len(A)))
  return out
def sky(I,pos,D):
  """for each (dE,dN): best common flux amplitude, delta chi2 relative to no source (background plane marginalised)"""
  yy,xx=np.mgrid[0:9,0:9]; N=np.zeros(len(pos));V=N.copy()
  for n,x,y,c,im,var,_ in I:
    M=np.linalg.inv(np.array([[c['CD1_1'],c['CD1_2']],[c['CD2_1'],c['CD2_2']]])*3600); sw=var**-.5; B=np.c_[np.ones(81),(xx-4).ravel()/9,(yy-4).ravel()/9]*sw[:,None]; Qb=np.linalg.qr(B)[0]; r=im*sw; r=r-Qb@(Qb.T@r)
    for j,(a,b) in enumerate(pos):
      dx,dy=M@np.array([a,b]); p=phot.prf(xx-x-dx,yy-y-dy).ravel()*sw; p=p-Qb@(Qb.T@p); N[j]+=p@r; V[j]+=p@p
  return N/V,N/np.sqrt(V)
def one(a):
  c,rows=a; L=pickle.load(open(O+f'cache/{c.TIC}.pkl','rb')); F=15000*10**(-.4*(c.Tmag-10)); o=dict(case=c.case,TIC=int(c.TIC)); D=c.duration_h
  Q=prepare(L,F); T=max(Q[-1][1][-1]-Q[0][1][0],20); Z=ser(Q,D); P,t0=refine(Z,c.period_d,c.t0_BTJD,D,T); o.update(P=P,t0=t0,baseline=T,nsec=len(Q),rot=[(q[0][1:5],q[4]) for q in Q if q[4]][:6])
  E=events(Z,P,t0); d,e,s=comb_(E); o.update(depth_ppt=d*1e3,err=e*1e3,sig=s,sig_given=comb_(events(Z,c.period_d,c.t0_BTJD))[2],n=len(E),chi2=float(((E[:,1]-d)**2/E[:,2]).sum()/max(len(E)-1,1)))
  sn=E[:,1]/np.sqrt(E[:,2]); o['top_events']=np.round(np.sort(sn)[::-1][:5],1).tolist(); o['sig_drop_top']=comb_(np.delete(E,sn.argmax(),0))[2]; o['frac_pos']=float((sn>0).mean())
  # robust: cap each event at +-4 sigma about the mean depth
  sec=[]
  for u in np.unique(E[:,3]): x=comb_(E[E[:,3]==u]); sec.append((int(u),int((E[:,3]==u).sum()),round(x[0]*1e3,2),round(x[1]*1e3,2),round(x[2],1)))
  o['sectors']=sec; o['sec_pos']=sum(x[4]>0 for x in sec); o['sec_gt1']=sum(x[4]>1 for x in sec); o['best_sec_removed']=min(comb_(E[E[:,3]!=u[0]])[2] for u in sec) if len(sec)>1 else 0
  for k,w in (('mult2',dict(mult=2.,deg=1)),('mult5',dict(mult=5.,deg=3))): o['sig_'+k]=comb_(events(ser(Q,D,**w),P,t0))[2]
  for key in('ap','my'):
    try: x=comb_(events(ser(prepare(L,F,key),D),P,t0)); o[key]=(round(x[0]*1e3,2),round(x[1]*1e3,2),round(x[2],1))
    except Exception as ex: o[key]=repr(ex)[:80]
  ph,M=scan(Z,P,t0,D); far=np.minimum(ph,P-ph)>1.3*D/24; near=np.minimum(ph,P-ph)>3.5*D/24; i=np.argmax(np.where(near,M,-9)); o.update(ph_std=M[near].std(),ph_max=M[i],ph_max_at=ph[i]/P,ph_min=M[near].min(),n_ph=int(near.sum()/3))
  # max over phase at 300 random nearby periods, real and inverted (local look-elsewhere)
  rng=np.random.default_rng(1); mm=[];mi=[]
  for p in P*np.exp(rng.uniform(-.25,.25,60)):
    if min(abs(p/P-k) for k in(1,.5,2,2/3,1.5,.75,4/3,.8,1.2,1.25))<.004: continue
    _,m=scan(Z,p,t0,D*2); mm.append(m.max());mi.append(-m.min())
  o.update(rand_max_mean=np.mean(mm),rand_max_max=np.max(mm),inv_max_mean=np.mean(mi),inv_max_max=np.max(mi))
  h=comb_(events(Z,P,t0+P/2)); o['half']=(round(h[0]*1e3,2),round(h[1]*1e3,2),round(h[2],1)); ev=E[:,0]%2; A,B=comb_(E[ev==0]),comb_(E[ev==1]); o['odd_even']=(round(A[0]*1e3,2),round(B[0]*1e3,2),round(abs(A[0]-B[0])/np.hypot(A[1],B[1]),1))
  # alias tests: P/2,P/3 depth of the extra events; 2P handled by odd/even
  o['third']=[round(comb_(events(Z,P,t0+P*k/3))[2],1) for k in(1,2)]
  hE=E[:len(E)//2],E[len(E)//2:]; o['halves']=[round(comb_(x)[2],1) for x in hE]
  # duration curve
  dc=[]
  for DD in(.34,.5,.75,1,1.4,2,2.8,4):
    z=comb_(events(ser(Q,DD,mult=max(3.,2.5*D/DD)),P,t0)); dc.append((DD,round(z[0]*1e3,2),round(z[2],1)))
  o['dur']=dc; o['t14max']=t14(P,c.M,c.R); 
  # contamination channels at the ephemeris
  for key,sg in(('bk',-1),('jx',1),('jy',1)):
    X=[]
    for n,x,y,q in L:
      z=clean(q,q[key].astype(float),1.)
      if z is not None: X.append((n,)+z+([],))
    o['ch_'+key]=round(comb_(events(ser(X,D),P,t0))[2],1)
  # distance of events from data gaps
  ed=np.concatenate([np.r_[q[1][0],[v for i in np.nonzero(np.diff(q[1])>.25)[0] for v in(q[1][i],q[1][i+1])],q[1][-1]] for q in Q]); nr=np.array([np.abs(ed-x).min()<.8 for x in E[:,4]]); o['edge_frac']=float((E[nr,1]/E[nr,2]).sum()/(E[:,1]/E[:,2]).sum()); o['sig_noedge']=comb_(E[~nr])[2]
  # sky
  I=diffimg(L,P,t0,D,F); g=np.arange(-45,45.1,3.); pos=[(a,b) for b in g for a in g]; am,sg=sky(I,pos,D); k=sg.argmax(); x0=sky(I,[(0,0)],D); mE=np.array(pos); w=np.exp(.5*(np.clip(sg,0,None)**2-sg.max()**2)); w/=w.sum(); cE,cN=(w@mE); sE,sN=np.sqrt(w@(mE-[cE,cN])**2); o['img']=dict(best=pos[k],snr_best=round(float(sg[k]),1),snr_star=round(float(x0[1][0]),1),depth_star_ppt=round(float(x0[0][0]/F*1e3),2),cen=(round(cE,1),round(cN,1)),cerr=(round(sE,1),round(sN,1)))
  nb=pd.read_csv(O+f'nb_{c.TIC}.csv') if os.path.exists(O+f'nb_{c.TIC}.csv') else None; R=[]
  if nb is not None and len(nb):
    nn=nb[(nb.sep<45)&nb.Tmag.notna()]; yr=5.5+((t0-2457000*0)/365.25) if 0 else 22.
    am2,sg2=sky(I,list(zip(nn.dE22,nn.dN22)),D) if len(nn) else ([],[])
    for (_,r),a2,s2 in zip(nn.iterrows(),am2,sg2):
      need=a2/(15000*10**(-.4*(r.Tmag-10))); R.append((int(r.ID),round(r.sep22,1),round(r.Tmag,1),round(float(s2),1),round(float(need),3)))
  o['neigh']=[r for r in R if r[2]-c.Tmag<7.5][:25]
  # figure
  fig,ax=plt.subplots(2,3,figsize=(15,8)); W=max(3.5*D/24,.2); ft=[];fx=[];fw=[]
  for n,t,x,er,_ in Q:
    m=np.round((t-t0)/P); dt=t-t0-m*P
    for q in np.unique(m):
      i=(m==q)&(np.abs(dt)<W); oo=i&(np.abs(dt)>.6*D/24)
      if (oo&(dt<0)).sum()<4 or (oo&(dt>0)).sum()<4: continue
      co=np.polyfit(dt[oo],x[oo],2,w=1/er[oo]); ft.append(dt[i]);fx.append(x[i]-np.polyval(co,dt[i]));fw.append(1/er[i]**2)
  ft,fx,fw=map(np.concatenate,(ft,fx,fw)); bw=D/24/5; b=np.round(ft/bw).astype(int); u=np.unique(b); y=np.array([np.average(np.clip(fx[b==q],-4/np.sqrt(fw[b==q])-d,4/np.sqrt(fw[b==q])),weights=fw[b==q]) for q in u]); ye=np.array([fw[b==q].sum()**-.5 for q in u])
  ax[0,0].errorbar(u*bw*24,y*1e3,ye*1e3,fmt='ko',ms=4); ax[0,0].axhline(0,c='.6'); ax[0,0].set_title(f'{c.case} P={P:.5f} {s:.1f}sig depth {d*1e3:.1f}ppt t14max {o["t14max"]:.2f}h')
  ax[0,1].plot(ph/P,M,lw=.6); ax[0,1].set_title('sig vs phase'); ax[0,2].errorbar(E[:,4],E[:,1]*1e3,np.sqrt(E[:,2])*1e3,fmt='.'); ax[0,2].axhline(d*1e3); ax[0,2].set_title('per event depth')
  ax[1,0].errorbar([x[0] for x in sec],[x[2] for x in sec],[x[3] for x in sec],fmt='o'); ax[1,0].axhline(0); ax[1,0].set_title('per sector')
  ax[1,1].imshow(sg.reshape(len(g),-1),origin='lower',extent=[-46.5,46.5,-46.5,46.5]); ax[1,1].plot(0,0,'r*'); ax[1,1].set_title('source map SNR (E right)')
  for r in R: 
    q=nn[nn.ID==r[0]].iloc[0]; ax[1,1].plot(q.dE22,q.dN22,'wo',ms=max(1,8-(r[2]-c.Tmag)),mfc='none')
  ims=sum(i[4]/i[5] for i in I)/sum(1/i[5] for i in I); ax[1,2].imshow(ims.reshape(9,9),origin='lower'); ax[1,2].set_title('stacked diff image (pixels)'); plt.tight_layout(); plt.savefig(O+f'{c.case}.png',dpi=60); plt.close()
  return o
def py(o): return {k:py(v) for k,v in o.items()} if isinstance(o,dict) else [py(x) for x in o] if isinstance(o,(list,tuple)) else o.item() if isinstance(o,np.generic) else o
if __name__=='__main__':
  c=pd.read_csv(O+'cases.csv'); sel=sys.argv[1].split(',') if len(sys.argv)>1 else list(c.case); R=[]
  with ProcessPoolExecutor(3) as ex:
    for o in ex.map(one,[(r,None) for _,r in c[c.case.isin(sel)].iterrows()]):
      json.dump(py(o),open(O+f'res_{o["case"]}.json','w')); print(json.dumps(py(o)),'\n',flush=True)
