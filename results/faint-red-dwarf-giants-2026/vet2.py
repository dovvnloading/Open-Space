"""Second selection: separate photometry of every first-round pass, with sectors 56 and later held out.
python vet2.py first.parquet OUT.csv [SHARD NSHARD]      (env HZ = folder holding tails/, see tails.py)"""
import sys,os,json,time,types
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'): os.environ[k]='1'
import numpy as np,pandas as pd,numba as nb,phot,srch
from concurrent.futures import ThreadPoolExecutor,ProcessPoolExecutor
from scan import star,flux,wm
GO=('t','f','bk','chi','jx','jy'); srch.DURS=np.array([.75,1.,1.4,2.,2.8,4.])/24; STEP=srch.STEP; HO=56
_g=None
def G():
  global _g
  if _g is None: _g=phot.Geo()
  return _g
def load(r,workers=12):
  """photometry and raw cutouts of one star, every sector"""
  pool=ThreadPoolExecutor(workers); J=[]; L=[]
  for n,f,x,y in G().find(r.ra,r.dec,r.pmra,r.pmdec,ep0=2016.0):
    z,x0,y0,row=phot.cut(n,f,x,y); J.append((n,x,y,z,x0,y0,[pool.submit(row,j) for j in range(2*phot.R+1)]))
  for n,x,y,z,x0,y0,F in J:
    try: C=np.array([g.result() for g in F])
    except Exception: continue
    q=phot.reduce_cut(C,x,y,x0,y0,z,r.ra,r.dec)
    if q is None: continue
    w=2*phot.R+1; D=C.reshape(w*w,-1).T; t=.5*(z['tstart']+z['tstop']); ok=(z['q']==0)&np.isfinite(D).all(1)&np.isfinite(t)&(D.sum(1)!=0)&(t>1000)
    q['pix']=D[ok]; q['wcs']=json.loads(str(z['wcs'])); L.append((n,x-x0,y-y0,q))
  pool.shutdown(); return L
def curves(L,F,sign=1,key='f',win=1.0):
  o=[]
  for n,x,y,q in L:
    a=dict(q,f=q[key]); p=srch.prep(*[a[k] for k in GO],F,win=win)
    if p: o.append((int(n[1:5]),(p[0],sign*p[1],p[2],p[3])))
  return o
@nb.njit(cache=True,fastmath=True)
def grid(t,dv,v,Ps,offs,tc,half):
  """significance at every (period, epoch) pair"""
  o=np.zeros((len(Ps),len(offs)))
  for i in range(len(Ps)):
    p=Ps[i]
    for j in range(len(offs)):
      N=0.;V=0.
      for k in range(len(t)):
        x=(t[k]-tc-offs[j])/p; x=(x-np.floor(x+.5))*p
        if -half<=x<half: N+=dv[k];V+=v[k]
      if V>0: o[i,j]=N/np.sqrt(V)
  return o
@nb.njit(cache=True,fastmath=True)
def scanphase(t,dv,v,W,lo,nq,tc,shifts):
  """best significance over periods W and nq epochs from tc+lo, and the same after moving the window by each shift (fraction of P)"""
  best=-9.;bi=0;bj=0; nul=np.full(len(shifts),-9.)
  for i in range(len(W)):
    p=W[i]; K=int(np.ceil(p/STEP)); N=np.zeros(K);V=np.zeros(K)
    for k in range(len(t)):
      x=(t[k]-tc-lo+STEP/2)/p; b=int((x-np.floor(x))*p/STEP)
      if b<K: N[b]+=dv[k];V[b]+=v[k]
    for j in range(nq):
      if V[j%K]>0:
        s=N[j%K]/np.sqrt(V[j%K])
        if s>best: best=s;bi=i;bj=j
      for m in range(len(shifts)):
        b=(j+int(shifts[m]*p/STEP))%K
        if V[b]>0: nul[m]=max(nul[m],N[b]/np.sqrt(V[b]))
  return best,bi,bj,nul
def ev(Q,P,t0,D,cap=99.):
  S=srch.ses(Q,D/24,cap); return srch.evaluate(Q,P,t0,D/24,S) if S else np.zeros((0,3))
def heldout(Qs,Qh,P,t0,D):
  """open the later sectors with the orbit known only from the earlier ones"""
  d=D/24; g,x,v=srch.ses(Qs,d,8.); t=g*STEP; T=max(t[-1]-t[0],1.); tc=t0+round((.5*(t[0]+t[-1])-t0)/P)*P
  dP=.25*d*P/(T/2+1e-9); K=14; Ps=P+dP*np.arange(-K,K+1); of=np.arange(-.8*d,.8*d+1e-9,STEP); s=grid(t,x*v,v,Ps,of,tc,STEP/2); b=s.max(); a=(s>0)&(s**2>=b*b-9); ok=Ps[a.any(1)]
  H=srch.ses(Qh,d,8.)
  if H is None: return dict(ho_n=0)
  g,x,v=H; t=g*STEP; u=np.abs(t-tc).max(); fine=.3*d*P/u; W=np.arange(ok.min()-dP/2,ok.max()+dP/2+fine,fine); W=W[:4000]
  lo,hi=of[a.any(0)].min(),of[a.any(0)].max(); nq=int(round((hi-lo)/STEP))+1; best,i,j,nul=scanphase(t,x*v,v,W,lo,nq,tc,np.linspace(.06,.94,100)); Pb,tb=W[i],tc+lo+j*STEP
  E=ev(Qh,Pb,tb,D); dep,err=wm(E); return dict(ho_n=len(E),ho_sig=float(best),ho_null=float(nul.max()),ho_rank=int((nul>=best).sum()),ho_depth=dep,ho_err=err,ho_P=float(Pb),ho_trials=len(W)*nq,s_sig=float(b))
def image(L,P,t0,D,sign):
  """difference-image position: best offset (arcsec E,N), its significance and how much better it is than the star's own place"""
  h=D/48; g=np.arange(-42,42.1,5.25); N=np.zeros((len(g),len(g)));V=N.copy(); w=2*phot.R+1; yy,xx=np.mgrid[0:w,0:w]; B=np.c_[np.ones(w*w),(xx-4).ravel()/w,(yy-4).ravel()/w]
  for n,x,y,q in L:
    t=q['t']; m=np.round((t-t0)/P); d=t-t0-m*P; good=(q['bk']<np.median(q['bk'])+max(6*srch.mad(q['bk']),.35*max(np.median(q['bk']),60)))&(q['chi']<np.median(q['chi'])+6*srch.mad(q['chi'])); A=[];W=[]; dt=np.median(np.diff(t))
    for e in np.unique(m[np.abs(d)<h]):
      i=good&(m==e)&(np.abs(d)<0.9*h); o=good&(m==e)&(np.abs(d)>1.4*h)&(np.abs(d)<1.4*h+max(3*h,.08))
      if i.sum()*dt<0.9*h or o[d<0].sum()*dt<h or o[d>0].sum()*dt<h: continue
      pi=q['pix'][i].mean(0); u=d[o]; X=np.c_[np.ones(len(u)),u]; c,*_=np.linalg.lstsq(X,q['pix'][o],rcond=None); r=q['pix'][o]-X@c
      A.append(sign*(c[0]+c[1]*d[i].mean()-pi)); W.append(r.var(0)*(1/i.sum()+1/o.sum())+1e-6)
    if not A: continue
    A=np.array(A);W=np.array(W); w1=1/W; im=(A*w1).sum(0)/w1.sum(0); iv=w1.sum(0)
    c=q['wcs']; M=np.linalg.inv(np.array([[c['CD1_1'],c['CD1_2']],[c['CD2_1'],c['CD2_2']]])*3600); sw=np.sqrt(iv); Qb,_=np.linalg.qr(B*sw[:,None])
    for a,de in enumerate(g):
      for b,ra in enumerate(g):
        dx,dy=M@np.array([ra,de]); p=phot.prf(xx-x-dx,yy-y-dy).ravel()*sw; p=p-Qb@(Qb.T@p); N[a,b]+=p@(im*sw); V[a,b]+=p@p
  if not V.any(): return dict(off=np.nan,offE=np.nan,offN=np.nan,snr_img=np.nan,snr_star=np.nan,worse=np.nan)
  s=N/np.sqrt(np.maximum(V,1e-9)); a,b=np.unravel_index(np.argmax(s),s.shape); c=len(g)//2
  return dict(off=float(np.hypot(g[a],g[b])),offE=float(g[b]),offN=float(g[a]),snr_img=float(s[a,b]),snr_star=float(s[c,c]),worse=float(np.sqrt(max(s[a,b]**2-max(s[c,c],0)**2,0))))
def phases(Q,P,t0,D):
  """the same box at every other phase of the orbit"""
  S=srch.ses(Q,D/24,8.); n=max(int(P/(.5*D/24)),8); z=[]
  for p in np.arange(1,n)/n:
    if min(p,1-p)*P<2*D/24: continue
    d,e=wm(srch.evaluate(Q,P,t0+p*P,D/24,S)); z.append((d/e,p,d))
  s=np.array(z); k=int(np.argmax(s[:,0])); h=int(np.argmin(np.abs(s[:,1]-.5))); return dict(sec=s[k,0],secph=s[k,1],secdep=s[k,2],sec50=s[h,0],sec50dep=s[h,2],osd=s[:,0].std())
def f8(E): d=wm(E)[0]; return float((((E[:,1]-d)**2)*E[:,2]).sum()/max(len(E)-1,1))
def vet(r):
  o=dict(id=int(r.id),sign=int(r.sign),it=int(r.it),P0=r.P,t00=r.t0,D0=r.D,stat0=r.stat,depth0=r.depth)
  try:
    t_=time.time(); R,M,_=star(r.MG); F=flux(r.T); L=load(r); A=curves(L,F,r.sign); Q=[q for _,q in A]; Qs=[q for s,q in A if s<HO]; Qh=[q for s,q in A if s>=HO]; o.update(ns=len(Qs),nh=len(Qh)); P,t0,D=r.P,r.t0,r.D
    if not Qs: return dict(o,error='no early sector')
    k=int(np.argmin(np.abs(srch.DURS*24-D))); T=max(Qs[-1][0][-1]-Qs[0][0][0],20.); f=srch.refine(Qs,P,t0,k,T); d,e=wm(ev(Qs,f['P'],f['t0'],f['D'])); o.update(s_stat=f['stat'],s_P=f['P'],s_t0=f['t0'],s_D=f['D'],s_n=f['n'],s_depth=d,s_err=e)
    P,t0,D=f['P'],f['t0'],f['D']
    if Qh:
      o.update(heldout(Qs,Qh,P,t0,D))
      if o.get('ho_sig',0)>=3.5: P=o['ho_P']; n=round((Qs[0][0][0]-t0)/P); tm=.5*(Qs[0][0][0]+Qs[-1][0][-1]); t0=t0+round((tm-t0)/f['P'])*f['P']
    k=int(np.argmin(np.abs(srch.DURS*24-D))); f=srch.refine(Q,P,t0,k,max(Q[-1][0][-1]-Q[0][0][0],20.)) if o.get('ho_sig',0)>=3.5 or not Qh else dict(P=P,t0=t0,D=D,stat=o['s_stat']); P,t0,D=f['P'],f['t0'],f['D']
    E=ev(Q,P,t0,D); d,e=wm(E); E8=ev(Q,P,t0,D,8.); o.update(P=P,t0=t0,D=D,stat=f['stat'],n=len(E),depth=d,derr=e,rp=R/0.009168*np.sqrt(max(d,0)),chi2=f8(E8))
    a,b=(wm(E8[E8[:,0].astype(int)%2==j]) for j in (0,1)); o.update(odddep=b[0],evendep=a[0],odd=abs(a[0]-b[0])/np.hypot(a[1],b[1]) if np.isfinite(a[1]+b[1]) else 0.)
    q=ev([q for _,q in curves(L,F,r.sign,'ap')],P,t0,D); o['ap_depth'],o['ap_err']=wm(q); o.update(phases(Q,P,t0,D)); o.update(image(L,P,t0,D,r.sign)); o['secs']=round(time.time()-t_,1)
  except Exception as ex: o['error']=repr(ex)[:150]
  return o
def gates(x):
  """frozen second-round rules on the output table"""
  ho=(x.ho_sig>=4)&(x.ho_rank==0)&(x.ho_depth/x.s_depth).between(1/1.6,1.6)
  sh=(x.chi2<=4)&(x.odd<=4)&(x.sec<np.maximum(6,.3*x.stat))&((x.osd<2)|(x.osd<.1*x.stat)); pos=(x.off<=21.1)|(x.worse<=3)
  return x.assign(g_held=ho.where(x.nh>0),g_shape=sh,g_place=pos)
if __name__=='__main__':
  d=pd.read_parquet(sys.argv[1]); 
  if len(sys.argv)>4: d=d.iloc[int(sys.argv[3])::int(sys.argv[4])]
  G(); t=time.time(); R=[]
  with ProcessPoolExecutor(4) as ex:
    for i,r in enumerate(ex.map(vet,[types.SimpleNamespace(**{k:(v.item() if hasattr(v,'item') else v) for k,v in x.items()}) for x in d.to_dict('records')])):
      R.append(r)
      if i%20==0: print(i,len(d),round(time.time()-t),flush=True)
  x=pd.DataFrame(R); x.to_csv(sys.argv[2],index=False,float_format='%.9g'); print(len(x),x.get('error',pd.Series(dtype=str)).notna().sum(),round(time.time()-t))
